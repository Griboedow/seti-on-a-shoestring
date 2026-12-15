"""Measure the changing polarization angle from spectral feed powers only."""
from pathlib import Path
import numpy as np
import json
import sys
import hashlib

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"bright_grid"))
import exposure

N = 1536
RM = 40.39


def pin(name):
    for path,digest in json.loads((HERE/(name+".json")).read_bytes()).items():
        b=(HERE/path).read_bytes()
        if not path.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==digest,path


def project(freq,rm):
    phi=2*rm*(299.792458/freq)**2
    g=np.stack((np.cos(phi),-np.sin(phi),np.ones_like(phi)),axis=1)
    return g,np.linalg.pinv(g)


def reduce_raw():
    import retrieve
    import h5py
    assert retrieve.check(retrieve.FILE)==json.loads((HERE/"source.json").read_bytes())
    with h5py.File(retrieve.FILE,"r") as f:
        ids=f["freq_channel"][:]
        freq=f["freq_MHz"][:]
        np.testing.assert_array_equal(ids,np.arange(1024))
        np.testing.assert_allclose(freq,800-ids*400/1024,atol=1e-10)
        assert f["onburst_data"].shape==(1024,2,32000)
        assert f["offburst_data"].shape==(1024,2,16000)
        reason=np.zeros(len(ids),int)
        std=np.zeros(len(ids))
        # One small batch at a time. Retain the temporal sums after channel selection.
        raw_q=np.empty((len(ids),48000),np.float32)
        raw_i=np.empty_like(raw_q)
        for j in range(0,len(ids),16):
            raw=np.concatenate([f[k][j:j+16] for k in ("offburst_data","onburst_data")],axis=2)
            for i,channel in enumerate(raw,j):
                valid=np.isfinite(channel)
                if not valid.all():
                    reason[i]=1 if not valid.any() else 2
                    continue
                power=abs(channel.astype(complex))**2
                off=power[:,:16000]
                if not (off.var(axis=1)>0).all():
                    reason[i]=3
                    continue
                scaled=power/off.mean(axis=1,keepdims=True)-1
                t=scaled.sum(axis=0)
                std[i]=t[:16000].std()
                if not std[i]:
                    reason[i]=3
                    continue
                raw_i[i]=t/std[i]
                raw_q[i]=(scaled[0]-scaled[1])/std[i]
    typical=float(np.median(std[reason==0]))
    reason[(reason==0)&((std<typical/2)|(std>2*typical))]=4
    keep=reason==0
    intensity=raw_i[keep].sum(axis=0,dtype=np.float64)
    center=int(np.convolve(intensity[16000:],np.ones(32),"valid").argmax())+16
    start=center-N//2
    assert start>=512 and start+N+512<=32000
    ids=ids[keep]
    freq=freq[keep]
    # The additional on-source samples only document window placement.
    on=np.arange(16000+start,16000+start+N)
    ix=np.r_[on,0:N]
    q=raw_q[keep][:,ix].astype(float)
    arr={"ids":ids, "reason":reason, "off_sd":std,
         "i":intensity[ix].reshape(2,N),
         "context":intensity[on[0]-512:on[-1]+513]}
    d=dict(n=int(keep.sum()), full_nan=int((reason==1).sum()), partial=int((reason==2).sum()),
           no_variance=int((reason==3).sum()), noisy=int((reason==4).sum()), typical=typical,
           center=center, start=start, transforms={})
    for key,rm,side in [("primary",RM,ids%2),("wrong",RM/2,ids%2),("halves",RM,(ids>=512).astype(int))]:
        bands=[]
        info=[]
        for j in [0,1]:
            which=side==j
            g,inv=project(freq[which],rm)
            condition=float(np.linalg.cond(g))
            info.append(dict(n=int(which.sum()),condition=condition))
            assert which.sum()>=64 and condition<5
            first,second,flat=inv@q[which]
            bands.append(first+1j*second)
        d["transforms"][key]=info
        p=np.stack(bands).reshape(2,2,N).transpose(1,0,2)
        arr[key]=p-p[1].mean(axis=-1,keepdims=True)
    arr["i"]-=arr["i"][1].mean()
    return arr,d


def bin_time(v,factor):
    return v.reshape(*v.shape[:-1],-1,factor).mean(axis=-1)


def measure(v,factor):
    x,blank=bin_time(v["primary"],factor)
    w,sd=exposure.weights(x,blank)
    cut=exposure.split(w) if np.any(exposure.products(w)[2]) else len(w)//2
    b=np.flatnonzero(np.diff(np.r_[False,w>0,False].astype(int)))
    if not len(b):
        return dict(cut=cut,lo=None,hi=None,length=0)
    runs=b.reshape(-1,2)
    lo,hi=runs[np.argmax(runs[:,1]-runs[:,0])]
    r=dict(cut=cut,lo=int(lo),hi=int(hi),length=int(hi-lo),active=int((w>0).sum()))
    for key in ("primary","wrong","halves"):
        y,off=bin_time(v[key],factor)
        p=y[:,lo:hi]
        psi=np.rad2deg(np.unwrap(np.angle(p),axis=-1))/2
        sigma=np.sqrt((abs(off)**2).mean(axis=1)/2)
        snr=(abs(p)/sigma[:,None]).min(axis=0)
        diff=p[0]*p[1].conj()
        r[key]=dict(span=np.ptp(psi,axis=1).tolist(),
                    middle=np.ptp(np.percentile(psi,[5,95],axis=1),axis=0).tolist(),
                    weaker_snr=float(np.median(snr)),
                    agreement=float(abs(np.exp(1j*np.angle(diff)).mean())))
    r["snr_ratio"]=r["primary"]["weaker_snr"]/r["wrong"]["weaker_snr"]
    r["swing_ok"]=bool(r["length"]>=40 and all(95<=a<=165 for a in r["primary"]["span"])
                       and r["primary"]["agreement"]>=.90)
    return r


def run(create=False):
    from audit import same
    pin("design")
    v,d=reduce_raw()
    d["readout"]={str(f):measure(v,f) for f in (8,4,1)}
    path=HERE/"profiles.npz"
    report=HERE/"reconstruction.json"
    if create and not path.exists() and not report.exists():
        np.savez_compressed(path,**v)
        report.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    with np.load(path,allow_pickle=False) as b:
        for k,r in v.items():
            np.testing.assert_allclose(r,b[k],atol=1e-8,rtol=1e-8)
    same(d,json.loads(report.read_bytes()),tol=1e-8)
    print({k:v for k,v in d.items() if k!="readout"})
    print(d["readout"]["8"])


if __name__=="__main__":
    sys.path.insert(0,str(HERE.parent/"chime_grid"))
    run("--create" in sys.argv)
