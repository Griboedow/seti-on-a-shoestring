"""Is the first-moment displacement the same at outburst onset and in the tail?"""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from extract import CACHE, PROJECT, process
from positions import load, path
from double import measures, estimate

N = 100000


def excess(t,signal,start,order):
    lo,hi = np.searchsorted(t,start+np.array([-60,60])/1440)
    dt = (t[lo:hi]-start)*1440
    base = (dt<-5)|(dt>30)
    keep = ((dt>-.2)&(dt<2.2))|((dt>5.8)&(dt<14.2))
    if keep.sum()!=7 or (dt<-5).sum()<14 or (dt>30).sum()<8:
        return None
    y = signal[lo:hi]
    model = np.polynomial.polynomial.polyvander(dt/60,order)
    expected = model @ np.linalg.lstsq(model[base],y[base],rcond=None)[0]
    return (y[keep]-expected[keep])/np.mean(expected[keep,0])


def location(x):
    delta = x[...,0]
    return np.sum(delta[...,None]*x[...,1:],axis=-2)/np.sum(delta**2,axis=-1,keepdims=True)


def controls(t,signal,start,clock,order):
    phase = (t-start)/clock.period
    tests=[]
    for i in np.arange(0,len(t),10):
        if abs(phase[i]-np.rint(phase[i]))>.1:
            continue
        extra = excess(t,signal,t[i],order)
        if extra is None or np.max(abs(extra[:,0]))>=.01:
            continue
        tests.append(extra)
    return np.array(tests)


def evaluate(sector,clock,order,rng):
    visits = pd.read_csv(CACHE/f"s{sector}.csv")
    events = visits[visits.main|visits.strict|visits.neg]
    t,data,center,_ = load(sector)
    matrix=WCS(fits.getheader(path(sector),2),naxis=2).celestial.pixel_scale_matrix
    axis = np.linalg.eigh(matrix.T @ matrix)[1][:,0]
    axis *= np.sign(axis[1])
    blocks=measures(t,data,center,clock,events.time,True)
    _,wave,_ = estimate(blocks.sum(axis=0))
    moments=np.column_stack((np.ones(len(t)),data[:,1:3]-center-data[:,3:5]))*data[:,0,None]
    for event in events[events.main & (events.lower_rise>.05)].itertuples():
        x = excess(t,moments,event.time,order)
        row = dict(sector=sector,order=order,time=event.time,background=event.background,used=False)
        if x is None or x[2:,0].mean()<.02:
            yield row,None
            continue
        early,late = location(x[:2]),location(x[2:])
        blanks = controls(t,moments,event.time,clock,order)
        add = blanks + x[:,0,None] * np.r_[1.,early]
        starts = location(add[:,:2])
        null = (starts-location(add[:,2:]))@axis
        add[:,2:,1:] += .2*(wave-early)*x[2:,0,None]
        drift = (starts-location(add[:,2:]))@axis
        row.update(used=True,mean_tail=x[2:,0].mean(),early=(early-wave)@axis,late=(late-wave)@axis,
                   change=(early-late)@axis,blanks=len(blanks),
                   null_lo=np.quantile(null,.025),null_hi=np.quantile(null,.975))
        ids=rng.integers(len(blanks),size=N)
        yield row,np.stack((null[ids],drift[ids]))


def report(rows,sims,order,flag):
    idx=[i for i,row in enumerate(rows) if row["used"] and not (flag and row["background"]>5)]
    values=np.array([rows[i]["change"] for i in idx])
    nulls,drifts=np.stack([sims[i] for i in idx],axis=1)
    null=nulls.mean(axis=0)
    cutoff=np.quantile(null,.99,method="higher")
    return dict(order=order,drop_warning=flag,n=len(idx),positive=int((values>0).sum()),
                mean=values.mean(),p=(1+np.sum(null>=values.mean()))/(N+1),
                cutoff=cutoff,hits=int(np.sum((drifts.mean(axis=0)>cutoff)&((drifts>0).sum(axis=0)>=3))),
                trials=N)


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]
    details,summaries=[],[]
    for sector in (19,60,20):
        if not (CACHE/f"s{sector}.csv").exists():
            process(sector,False)
    for order in (2,1):
        rng=np.random.default_rng(413811)
        events=[e for sector in (19,60,20) for e in evaluate(sector,clock,order,rng)]
        rows,sims=zip(*events)
        details.extend(rows)
        summaries.extend(report(rows,sims,order,flag) for flag in (False,True))
    for name,rows in [("cooling",details),("cooling_test",summaries)]:
        result=pd.DataFrame(rows)
        print(result.to_string(index=False))
        result.to_csv(name+".csv",index=False,float_format="%.13g")


if __name__=="__main__":
    run()
