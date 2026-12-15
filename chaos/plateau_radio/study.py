"""Insert paired commands on one continuous pass. Pool only within prescribed blocks."""
import json
import sys
import numpy as np
from capture import HERE,archive,pin
sys.path.insert(0,str(HERE.parent/"plateau_link"))
from trains import pooled,transmit,local,wrap,D

WIDTHS=(10,25,50,125,250)
BLOCKS=(1,4,16,64,128)


def packet(z,width,base):
    y=z.reshape(2,-1,4,width//base).astype(complex).mean(axis=-1)
    y[...,2]=np.nan
    assert (y[...,[0,1,3]]!=0).all()
    return y


def measured(y):
    # Recover the uncommanded slope in each group of four packets for diagnostics.
    a=np.angle(y)
    r=wrap(a[...,[0,1,3]]@[2.,-3.,1.])
    q=a.reshape(2,-1,4,4)[...,[0,1,3]].reshape(2,-1,12)
    dt=np.diff([0,1,3,4,5,7,8,9,11,12,13,15])
    b=wrap(q[...,1:2]-q[...,:1])
    v=wrap(np.diff(q,axis=-1)-b*dt)
    # OLS on the lifted four-packet segment with just a linear drift and an intercept.
    tick=np.r_[0,np.cumsum(dt)].astype(float)
    tick-=tick.mean()
    slope=b[...,0]+np.cumsum(v,axis=-1)@tick[1:]/(tick@tick)
    change=np.abs(np.rad2deg(wrap(np.diff(slope,axis=-1))))
    return dict(power=np.mean(abs(y[...,[0,1,3]])**2,axis=(1,2)).tolist(),
                rms_deg=np.rad2deg(np.mean(r*r,axis=1)**.5).tolist(),
                change_median_deg=np.median(change,axis=-1).tolist(),
                change_p90_deg=np.quantile(change,.9,axis=-1).tolist())


def rows(stat,sign):
    good=stat*sign[None]>0
    joint=good.all(axis=0)
    return dict(count=int(joint.size),station=good.sum(axis=(1,2)).tolist(),
                both=int(joint.sum()),rate=float(joint.mean()),
                per_s=float(joint.sum()/len(sign)/513),
                both_halves=joint.reshape(len(sign),2,-1).sum(axis=(0,2)).tolist(),
                fraction_halves=joint.reshape(len(sign),2,-1).mean(axis=(0,2)).tolist())


def schedule(width):
    n=512000//(4*width)
    rng=np.random.default_rng([46532,width])
    bits=2*rng.integers(2,size=(16,n))-1
    sign=np.vstack((bits,-bits))
    x,c=rng.uniform(-np.pi,np.pi,size=(2,len(sign)))
    p,d=transmit(x,c,sign)
    return sign,p,d


def score(y,code):
    sign,p,d=code
    a=np.angle(y)[:,None]
    n=y.shape[1]
    result=dict(packets=n,**measured(y))
    passive=wrap(a+p[None])
    result["local"]=rows(local(passive,-1),sign)
    neg=local(wrap(a+d[None]),1)
    r=a[...,[0,1,3]]@np.array([2.,-3.,1.])
    np.testing.assert_allclose(neg,np.sin(r+4*D*sign),atol=1e-12,rtol=1e-12)
    result["doubler"]=rows(neg,sign)
    group=result["pooled"]={}
    for length in BLOCKS:
        assert n%(length*2)==0
        steps=pooled(passive.reshape(2,len(sign),n//length,length,4))
        group[str(length)]=rows(steps.reshape(2,len(sign),n),sign)
    return result


def report():
    pin("design")
    pin("model")
    pin("measurements")
    with np.load(HERE/"integrals.npz",allow_pickle=False) as b:
        result=archive.tune(b["pilot"])
        for w in WIDTHS:
            code=schedule(w)
            result[str(w)]=score(packet(b["clean"],w,5),code)
            if w==10:
                result["guard"]=score(packet(b["guard"],w,10),code)
        contrast=np.array(result["10"]["power"])/result["guard"]["power"]
        result["contrast"]=contrast.tolist()
        result["usable"]=bool(min(result["peak_over_median"])>=100 and min(contrast)>=4)
    return result


if __name__=="__main__":
    data=report()
    dst=HERE/"scores.json"
    if not dst.exists():
        dst.write_bytes((json.dumps(data,indent=2,allow_nan=False)+"\n").encode())
    print({k:v for k,v in data.items() if not isinstance(v,dict)})
    for k,row in data.items():
        if isinstance(row,dict):
            print(k,"rms",np.round(row["rms_deg"],3),"drift",np.round(row["change_median_deg"],3))
            for z in [row["local"],row["doubler"],*row["pooled"].values()]:
                print(np.round([z["rate"],*z["fraction_halves"]],5))
