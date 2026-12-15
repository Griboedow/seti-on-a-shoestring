"""Compare wrapped decisions under a shared, divisible readout budget."""
import json
import numpy as np
from dynamics import D,DIFF,HERE,DESIGNS,HALF,LEVELS,SIGMA,drives,probability,schedule,wrap

CHANNELS={"raw":None,"half":.5,"limit":2/3,"equal":1.,"twice":2.,"perfect":np.inf}


def score(q,p,sign):
    keep=np.min(q[...,1:],axis=-1)>=.1
    curve=p[...,:3]@DIFF
    corrected=wrap(q[...,0]-curve)
    target=wrap(corrected-4*sign*D)
    result=dict(n=int(keep.size),retained=int(keep.sum()),coverage=float(keep.mean()),
                error_rms_deg=float(np.rad2deg(np.mean(target[keep]**2)**.5)))
    for label,rho in CHANNELS.items():
        sd=(6+(4/rho if rho else 0))*SIGMA/np.sqrt(3.)
        a=q[...,0] if rho is None else corrected
        chance=probability(sign*a,sd)
        result[label]=float(np.where(keep,chance,0.).mean())
    return result


def report(b):
    ref=SIGMA*np.sqrt(12)
    truth={k:float(probability(4*D,(6+4/r)*SIGMA/np.sqrt(3))) for k,r in CHANNELS.items() if r}
    truth["passive"]=float(probability(2*D,ref))
    truth["raw"]={str(v):float(probability(4*D,np.hypot(ref,np.sqrt(6)*np.deg2rad(v))))
                  for v in LEVELS}
    truth["raw"].update(uniform=.5,affine=truth["perfect"])
    d={"ideal":truth}
    for name in DESIGNS:
        series=d[name]={}
        for key,p in drives():
            q=b[name+"_"+key]
            series[key]=score(q,p,HALF)
            if key=="uniform":
                other=b[name+"_fine"]
                both=np.minimum(q[:,::64,1:].min(axis=-1),other[...,1:].min(axis=-1))>=.1
                err=np.abs(wrap(q[:,::64,0]-other[...,0]))
                series["refinement"]=dict(used=int(both.sum()),error=float(err[both].max()))
    s,g=schedule()
    q=b["stream"]
    d["stream"]=dict(overall=score(q,g,s),
                     by_packet=[score(a,p,v) for a,p,v in zip(q,g,s,strict=True)])
    return d


if __name__=="__main__":
    with np.load(HERE/"measured.npz",allow_pickle=False) as b:
        d=report(b)
    file=HERE/"scores.json"
    if not file.exists():
        file.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    print(d["ideal"])
    for name in DESIGNS:
        print(name,d[name]["uniform"],d[name]["refinement"])
        print("Raw",[(k,round(v["raw"],5)) for k,v in d[name].items() if "raw" in v])
    print("Stream",d["stream"]["overall"])
