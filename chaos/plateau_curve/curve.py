"""Eliminate unknown levels before fitting a polynomial clock on incomplete reads."""
import json
import numpy as np
from ranges import HERE,WINDOWS,archive,study,pin
from trains import pooled,transmit,local,wrap,reads

N=128
WIDTHS=(10,125,250)


def design(degree,transfer=False):
    ticks=(np.arange(N)[:,None]*4+np.array([0,1,3])).ravel()
    time=(ticks-2*N)/(2*N)
    group=(ticks+3)//4
    lookup=np.eye(N+1)[group]
    means=lookup.T/lookup.sum(axis=0)[:,None]
    x=time[:,None]**np.arange(1,degree+1)
    fit=ticks<(2 if transfer else 4)*N
    g=group[fit]
    # The last group on the fit side can be partial.
    design=lookup[fit,:g.max()+1]
    sub=design@(design.T/design.sum(axis=0)[:,None])
    center=np.eye(len(sub))-sub
    z=center@x[fit]
    b=np.zeros((degree,len(time)))
    b[:,fit]=np.linalg.pinv(z)@center
    # The group straddling the cut is excluded from all transferred step estimates.
    start=1+N//2 if transfer else 0
    delta=np.diff(means[start:],axis=0)
    weights=delta-(delta@x)@b
    return weights,b,x,lookup,means


def lift(q):
    flat=reads(q).reshape(*q.shape[:-2],3*N)
    t=(4*np.arange(N)[:,None]+[0,1,3]).ravel()
    provisional=wrap(flat[...,1:2]-flat[...,:1])
    residual=wrap(np.diff(flat,axis=-1)-provisional*np.diff(t))
    return np.concatenate((np.zeros_like(provisional),np.cumsum(residual,axis=-1)),axis=-1)


def contents(j,w):
    n=512000//(4*w)
    rng=np.random.default_rng([46533,j,w])
    s=2*rng.integers(2,size=(16,n))-1
    sign=np.vstack((s,-s))
    x,c=rng.uniform(-np.pi,np.pi,size=(2,len(sign)))
    p,d=transmit(x,c,sign)
    return sign,p,d


def score(y,code,w):
    sign,p,d=code
    a=np.angle(y)
    q=wrap(a[:,None]+p[None])
    short=pooled(q.reshape(2,len(sign),-1,4,4)).reshape(2,len(sign),-1)
    result=dict(power=np.mean(abs(y[...,[0,1,3]])**2,axis=(1,2)).tolist(),
                packets=int(y.shape[1]),short=study.rows(short,sign),
                doubler=study.rows(local(wrap(a[:,None]+d[None]),1),sign))
    grouped=q.reshape(2,len(sign),-1,N,4)
    flat=lift(grouped)
    native=lift(a.reshape(2,-1,N,4))
    for degree in (1,2,3):
        weights,b,x,lookup,means=design(degree)
        step=(flat@weights.T).reshape(2,len(sign),-1)
        if degree==1:
            np.testing.assert_allclose(step,pooled(grouped).reshape(step.shape),atol=2e-10)
        values=study.rows(step,sign)
        params=native@b.T
        clean=native-params@x.T
        residual=clean-(clean@means.T)@lookup.T
        dof=3*N-(N+1)-degree
        values["residual_per_dof"]=(np.sum(residual**2,axis=-1)/dof).tolist()
        values["linear_noise_rms_ratio"]=float(np.mean(np.sum(weights**2,axis=-1))**.5)
        if degree==2:
            values["drift_hz_s"]=(params[...,1]/(np.pi*(2*N*w/1000)**2)).tolist()
        if degree<=2:
            wt=design(degree,True)[0]
            r=(flat@wt.T).reshape(2,len(sign),-1)
            truth=sign.reshape(len(sign),-1,N)[:,:,1+N//2:].reshape(len(sign),-1)
            values["transfer"]=study.rows(r,truth)
        result[str(degree)]=values
    return result


def report():
    for k in ("design","acquisition","model","measurements"):
        pin(k)
    output={}
    for j,key in enumerate(WINDOWS):
        with np.load(HERE/(key+".npz"),allow_pickle=False) as b:
            r=output[key]=archive.tune(b["pilot"])
            for width in WIDTHS:
                code=contents(j,width)
                r[str(width)]=score(study.packet(b["clean"],width,5),code,width)
                if width==10:
                    r["guard"]=score(study.packet(b["guard"],width,10),code,width)
            contrast=np.array(r["10"]["power"])/r["guard"]["power"]
            r["contrast"]=contrast.tolist()
            r["usable"]=bool(min(r["peak_over_median"])>=100 and min(contrast)>=4)
    return output


if __name__=="__main__":
    d=report()
    dst=HERE/"scores.json"
    if not dst.exists():
        dst.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    for k,entry in d.items():
        print(k,entry["frequency_hz"],entry["contrast"],entry["usable"])
        for w in ("10","125","250","guard"):
            row=entry[w]
            print(w,np.round([row[s]["rate"] for s in ("short","doubler","1","2","3")]+
                  [row[s]["transfer"]["rate"] for s in ("1","2")],5))
        print("Drift, Hz per second",np.round(entry["250"]["2"]["drift_hz_s"],7))
