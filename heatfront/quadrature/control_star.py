"""Diagnose the sole comparison-field outlier without dropping it from the test."""
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from field import files,get,window
from measure import HERE,PROJECT,load,path,extended,solve,metrics


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    starts=pd.concat([pd.read_csv(HERE.parent/"flares"/p) for p in ("events.csv","later_events.csv")])
    rows=[]
    for rec in files().query("tic==149833117").itertuples():
        t0,dt0,_,_,meta=window(path(rec.sector))
        tc,dtc,data,axis,_=window(get(rec))
        t=tc+dtc
        sap=data[:,0]/np.median(data[:,0])
        pos=data[:,1:3]-data[:,3:5]
        center=np.median(pos,axis=0)
        f=np.linspace(.5,12,23001)
        ls=LombScargle(t,sap)
        power=ls.power(f)
        main=f[np.argmax(power)]
        amp=np.linalg.norm(ls.model_parameters(main)[1:])
        target_amp=np.linalg.norm(ls.model_parameters(1/clock.period)[1:])
        idx=np.searchsorted(t0,tc)
        close=np.minimum(abs(tc-t0[np.maximum(idx-1,0)]),abs(tc-t0[np.minimum(idx,len(t0)-1)]))
        keep=close<=2/1440
        target_t=tc[keep]+np.interp(tc[keep],t0,dt0)
        x,y,c,_=load(rec.sector)
        events=starts[starts.sector==rec.sector].time.values
        template=solve(extended(x,y,c,clock,events,True,2).sum(axis=0))
        wave=lambda a: np.column_stack([f(a*j) for j in (1,2) for f in (np.cos,np.sin)])
        signal=wave(2*np.pi*(target_t-clock.epoch)/clock.period)@template[:,0]
        additional=np.column_stack([f(2*np.pi*main*(t[keep]-t.mean())*j)
                                    for j in (1,2,3,4) for f in (np.cos,np.sin)])
        for label,bg in (("original",None),("filtered",additional)):
            raw=data[keep].copy()
            raw[:,0]=sap[keep]+signal
            raw[:,1:3]=center+data[keep,3:5]+(pos[keep]-center)*sap[keep,None]/raw[:,:1]
            first=solve(extended(target_t,raw,center,clock,events,True,2,bg=bg).sum(axis=0))
            along=metrics(first,axis,.003106*meta["crowd"])[0]
            perp=metrics(first,np.array([-axis[1],axis[0]]),.003106*meta["crowd"])[0]
            rows.append(dict(sector=rec.sector,condition=label,frequency=main,power=max(power),
                             amplitude=amp,orbital_freq_amplitude=target_amp,
                             spread=np.std(sap),position_noise=np.linalg.norm(np.std(pos,axis=0)),
                             along=along,across=perp))
    out=pd.DataFrame(rows)
    print(out.to_string(index=False))
    out.to_csv("control_star.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    run()
