"""Test whether a quiet-image pointing response accounts for the flare-template error."""
import numpy as np
import pandas as pd

from image import (ROOT,PROJECT,MANIFEST,coefficients,load,read,extended,flare,
                   blocks,images,project,extract,norm,delta)


def learn(t,data,center,clock,starts,flux):
    selected=extended(t,data,center,clock,starts.time.values,True,2,window=60,design=True)
    response={}
    for times,m,_ in selected:
        idx=np.searchsorted(t,times)
        dt=times-times.mean()
        design=np.column_stack((m[:,:4],np.ones(len(idx)),dt,dt**2,data[idx,3:5]))
        fit=np.linalg.lstsq(design,flux[idx],rcond=None)[0]
        block=int((times[0]-t[0])/2)
        assert block==int((times[-1]-t[0])/2)
        response[block]=fit[-2:]
    return response


def event_images(t,data,flux,inside,signals,response,gap=5.):
    frames=[]
    ids=np.array(list(response))
    common=np.median(np.stack(list(response.values())),axis=0)
    for start in signals:
        i=int((start-t[0])/2)
        j=ids[np.argmin(abs(i-ids))]
        ok=abs(t-start)<60/1440
        dt=(t[ok]-start)*1440
        base=(dt<-gap)|(dt>30)
        use=(dt>-.1)&(dt<9.5)
        cadence=int(round(86400*np.median(np.diff(t[:100]))))
        if base.sum()<1800//cadence or use.sum()!=600//cadence:
            continue
        x=np.column_stack((np.ones(len(dt)),dt))
        stack=[]
        for slopes in (0*common,response[j],common):
            corrected=flux[ok]-data[ok,3:5]@slopes
            pred=x@np.linalg.lstsq(x[base],corrected[base],rcond=None)[0]
            residual=(corrected-pred)[use]
            extra=residual[:,inside].sum(axis=1)
            stack.append(np.r_[extra@residual,extra@extra])
        frames.append(stack)
    return np.stack(frames,axis=1)


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    events=pd.concat([pd.read_csv(ROOT.parent/"flares"/(p+"events.csv")) for p in ("","later_")])
    original=pd.read_csv("scores.csv").query("window==60").set_index(["sector","zone","wave"])
    rows=[]
    for rec in pd.read_csv(MANIFEST).itertuples():
        t,data,center,mask=load(rec.sector)
        flux,inside,grid,_,_=read(rec,t,data,mask)
        starts=events[events.sector==rec.sector]
        signals=starts[starts.main].time.values
        response=learn(t,data,center,clock,starts,flux)
        stack=event_images(t,data,flux,inside,signals,response)
        base,n=flare(t,flux,inside,signals)
        earlier=event_images(t,data,flux,inside,signals,response,gap=.1)[0]
        assert n==stack.shape[1] and n>=1
        table=blocks(t,data,center,clock,starts.time.values,flux,60)
        full=images(table.sum(axis=0),inside)[0]
        fold=np.stack([images(table[j::2].sum(axis=0),inside)[0] for j in (0,1)])
        axis,prior=coefficients(rec.sector)
        factors=prior[1:]/prior[0]
        for tag,frames in zip(("original","local","median","early_gap"),[*stack,earlier]):
            raw=frames.sum(axis=0,keepdims=True)
            test=np.concatenate((raw,raw-frames),axis=0) if n>1 else raw
            F=test[:,:-1]/test[:,[-1]]
            if tag=="original":
                np.testing.assert_allclose(F[0],base,atol=1e-8)
            loc=(F[:,inside]-full[0,inside])@mask@axis
            for zone,idx in (("shape",inside),("outer",~inside)):
                mat=project(grid[idx])
                split=fold[...,idx]@mat
                pred,y=extract(split[:,None],F[:,idx]@mat,factors)
                gain=delta(pred,y)/norm(y)
                for k,key in enumerate(("P","H")):
                    values=gain[:,k]
                    if tag=="original":
                        expected=original.loc[(rec.sector,zone,key)].gain
                        np.testing.assert_allclose(values[0],expected,atol=1e-7)
                    rows.append(dict(sector=rec.sector,case=tag,wave=key,zone=zone,n=n,F=loc[0],
                                     expected=prior[0],displacement=loc[0]-prior[0],
                                     gain=values[0],without_min=values[1:].min() if n>1 else np.nan,
                                     without_max=values[1:].max() if n>1 else np.nan))
    table=pd.DataFrame(rows)
    print(table.query("wave=='P'").pivot(index=["sector","zone"],columns="case",values="gain"))
    print(table.query("wave=='P' and zone=='shape'").pivot(index="sector",columns="case",values="displacement"))
    table.to_csv("pointing.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
