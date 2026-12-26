"""Estimate variability positions from the SAP moment harmonics."""
import numpy as np
import pandas as pd

from extract import PROJECT, baseline
from positions import load


def measures(t,data,center,clock,events,corrected):
    angle = 2*np.pi*(t-clock.epoch)/clock.period
    waves = np.stack((np.cos(angle),np.sin(angle),np.cos(2*angle),np.sin(2*angle)),axis=1)
    sap = data[:,0]/np.median(data[:,0])
    x = data[:,1:3]-center - corrected*data[:,3:5]
    y = np.column_stack((sap,sap[:,None]*x))
    y = np.column_stack((y, y + .005*waves[:,2,None]*np.array([1.,0.75,-.5])))
    cadence = int(round(86400*np.median(np.diff(t))))
    use = (abs(sap/baseline(t,sap,1800//cadence).ravel()-1)<.01)
    for event in events:
        use &= abs(t-event)>30/1440
    blocks = ((t-t[0])/2).astype(int)
    out=[]
    for block in np.unique(blocks):
        ok = (blocks==block)&use
        if ok.sum()<36000//cadence:
            continue
        dt = t[ok]-np.mean(t[ok])
        design = np.stack((np.ones(len(dt)),dt,dt**2),axis=1)
        if corrected:
            design = np.column_stack((design,data[ok,3:5]))
        m = np.column_stack((waves[ok],y[ok]))
        resid = m - design @ np.linalg.lstsq(design,m,rcond=None)[0]
        out.append(resid[:,:4].T @ resid)
    return np.array(out)


def estimate(arr):
    b = np.linalg.solve(arr[...,:4],arr[...,4:])
    a,extra = b[...,:3],b[...,3:]-b[...,:3]
    c = a[...,2,:]
    first = np.sum(a[...,:2,:]*a[...,:2,0,None],axis=-2)
    assert np.max(abs(extra[...,2,:]-[.005,.00375,-.0025]))<1e-10
    return np.asarray(c[...,0]),c[...,1:]/c[...,0,None],first[...,1:]/first[...,0,None]


def run():
    clock = pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    events = pd.read_csv("events.csv")
    positions = pd.read_csv("positions.csv")
    rng = np.random.default_rng(413811)
    result=[]
    for sector in (19,60):
        t,data,center,_ = load(sector)
        for corrected in (True,False):
            blocks = measures(t,data,center,clock,events.query("sector==@sector").time,corrected)
            weights = rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=20000)
            amps,second,first = estimate(np.einsum("nb,bjk->njk",weights,blocks))
            c2,d2,d1 = estimate(blocks.sum(axis=0))
            for signal,locations,nominal in [(1,first,d1),(2,second,d2)]:
                row = dict(sector=sector,blocks=len(blocks),corrected=corrected,harmonic=signal,C2=float(c2),
                           C2_low=np.quantile(amps,.025),C2_high=np.quantile(amps,.975),
                           col=nominal[0],row=nominal[1],
                           radius95=np.quantile(np.linalg.norm(locations-nominal,axis=1),.95))
                if corrected:
                    dist = np.linalg.norm(positions[positions.sector==sector][["col","row"]].values-nominal,axis=1)
                    row["closest_flare"]=dist.min()
                    row["farthest_flare"]=dist.max()
                result.append(row)
    result = pd.DataFrame(result)
    print(result.to_string(index=False))
    result.to_csv("double.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    run()
