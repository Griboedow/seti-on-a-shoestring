"""Learn two fixed flux vectors, then test them unchanged against a continuous null."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,hashlib,json

ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
N=19999
CORR=[0.,.5,.9]

def sha(name):
    return hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()

def inputs():
    return {f:sha(f) for f in ["stars.py","visits.py","levels.py","protocol.md","cohort.csv",
                 "fields.csv","early_raw.csv","early_visits.csv","early_manifest.csv"]}

def arrays(q):
    g=q.sort_values("mjd")
    return g.mjd.to_numpy(),g[["f1","f2"]].to_numpy(),g[["e1","e2"]].to_numpy()

def recurrence(t,high,origin):
    season=np.cos((t-origin)*(2*np.pi/365.25))>=0.
    changes=int((high[1:]!=high[:-1]).sum())
    both=all(np.any((high==h)&(season==s)) for h in (True,False) for s in (True,False))
    return dict(high_count=int(high.sum()),low_count=int((~high).sum()),switches=changes,
                directions=both,recurs=bool(high.sum()>=3 and (~high).sum()>=3 and changes>=2 and both))

def classify(f,e,lo,hi):
    dist0=np.sum(((f-lo)/e)**2,axis=-1)
    dist1=np.sum(((f-hi)/e)**2,axis=-1)
    return dist1<dist0,np.minimum(dist0,dist1)

def project(f,e,lo,hi):
    # All model differences lie along a single line in the whitened plane.
    step=(hi-lo)/e
    length=np.linalg.norm(step,axis=1)
    scale=np.maximum(length,1.e-14)
    v=(((f-lo)/e)*step).sum(axis=1)/scale
    return v,length

def advantage(v,length,p):
    # The common orthogonal density cancels.
    binary=np.logaddexp(np.log1p(-p)-.5*v*v,np.log(p)-.5*(v-length)**2)
    variance=1.+p*(1.-p)*length**2
    normal=-.5*(np.log(variance)+(v-p*length)**2/variance)
    return (binary-normal).sum(axis=-1)

def fit(t,f,e):
    if len(t)<8:return dict(n=len(t),eligible=False)
    assert np.isfinite(f).all() and (e>0).all() and (f>0).all()
    order=np.argsort(f[:,1],kind="stable")
    best=np.inf
    w=1/e**2
    for j in range(3,len(f)-2):
        if f[order[j-1],1]>=f[order[j],1]:continue
        means=[];errs=[];cost=0.
        for ix in (order[:j],order[j:]):
            mu=np.average(f[ix],axis=0,weights=w[ix])
            means.append(mu)
            errs.append(1./w[ix].sum(axis=0))
            cost+=np.sum(w[ix]*(f[ix]-mu)**2)
        if cost<best:
            best=cost;lo,hi=means;err=np.sqrt(np.sum(errs,axis=0));p=1.-j/len(f)
    if not np.isfinite(best):return dict(n=len(t),eligible=False)
    difference=hi-lo
    snr=difference/err
    colour=difference[0]/difference[1]
    frac=difference[1]/np.mean(f[:,1])
    v,l=project(f,e,lo,hi)
    score=float(advantage(v,l,p))
    high,d2=classify(f,e,lo,hi)
    state=recurrence(t,high,t[0])
    shape=bool(.03<colour<1.40)
    amplitude=bool(frac>=.05 and snr[0]>=2 and snr[1]>=4)
    return dict(n=len(t),eligible=state["recurs"] and shape and amplitude,
        origin=t[0],lo1=lo[0],lo2=lo[1],hi1=hi[0],hi2=hi[1],p_high=p,
        step_ratio=colour,step_fraction=frac,snr1=snr[0],snr2=snr[1],
        amplitude=amplitude,colour=shape,fit_chi2=best,mean_dist2=d2.mean(),advantage=score,**state)

def validate(t,f,e,learned,seed=None):
    if len(t)<8 or not np.isfinite(learned.get("lo1",np.nan)):
        return dict(n=len(t),coverage=False,passes=False)
    lo=np.array([learned["lo1"],learned["lo2"]])
    hi=np.array([learned["hi1"],learned["hi2"]])
    p=learned["p_high"]
    v,l=project(f,e,lo,hi)
    score=float(advantage(v,l,p))
    high,d2=classify(f,e,lo,hi)
    state=recurrence(t,high,learned["origin"])
    fits=bool(state["recurs"] and score>0 and d2.mean()<6.)
    out=dict(n=len(t),coverage=True,mean_dist2=d2.mean(),advantage=score,consistent=fits,**state)
    if seed is None:return out
    rng=np.random.default_rng(seed)
    ranks=[]
    for j,rho in enumerate(CORR):
        noise=rng.standard_normal((N,len(t)))
        latent=rng.standard_normal((N,len(t)))
        if rho:
            decay=rho**(np.diff(t)/182.625)
            for i,k in enumerate(decay):
                latent[:,i+1]=latent[:,i]*k+latent[:,i+1]*np.sqrt(1.-k*k)
        alt=l*(p+np.sqrt(p*(1.-p))*latent)+noise
        llr=advantage(alt,l,p)
        rank=float((1+np.sum(llr>=score-1.e-10))/(N+1))
        ranks.append(rank)
        out[f"rank_{j}"]=rank
    out["adjusted"]=min(1.,3*max(ranks))
    out["passes"]=bool(fits and out["adjusted"]<.05)
    return out

def learn():
    cohort=pd.read_csv(ROOT/"cohort.csv",dtype={"name":str})
    d=pd.read_csv(ROOT/"early_visits.csv")
    f=pd.read_csv(ROOT/"fields.csv",dtype={"name":str})
    rows=[]
    for h in f.itertuples():
        t,x,e=arrays(d[(d.field==h.field)&(d.slot==h.slot)])
        rows.append(dict(field=h.field,slot=h.slot,name=h.name,designation=h.designation,
                     sample=h.sample if h.slot==0 else "field",**fit(t,x,e)))
    form=pd.DataFrame(rows)
    assert len(form[form.slot==0])==len(cohort)
    form.to_csv(ROOT/"early_levels.csv",index=False,float_format="%.14g",lineterminator="\n")
    form=pd.read_csv(ROOT/"early_levels.csv",dtype={"name":str})
    shortlist=(form[(form["sample"]=="candidate")&form.eligible]
        .sort_values(["advantage","field"],ascending=[False,True]).head(3))
    shortlist.to_csv(ROOT/"predictions.csv",index=False,float_format="%.14g",lineterminator="\n")
    lock=dict(inputs=inputs(),levels=sha("early_levels.csv"),predictions=sha("predictions.csv"),
              selected=shortlist.field.tolist())
    (ROOT/"prediction.json").write_text(json.dumps(lock,indent=2))
    print(form.groupby("sample").agg(total=("field","size"),usable=("n",lambda x:(x>=8).sum()),
                variable=("amplitude","sum"),eligible=("eligible","sum")).to_string())
    print(shortlist[["field","name","n","step_fraction","step_ratio","advantage"]].to_string(index=False))

def test():
    lock=json.loads((ROOT/"prediction.json").read_text())
    assert inputs()==lock["inputs"] and sha("predictions.csv")==lock["predictions"]
    assert sha("early_levels.csv")==lock["levels"]
    train=pd.read_csv(ROOT/"early_levels.csv",dtype={"name":str})
    d=pd.read_csv(ROOT/"late_visits.csv")
    results=[]
    for j,row in train.iterrows():
        field,slot=row.field,row.slot
        selected=slot==0 and field in lock["selected"]
        t,x,e=arrays(d[(d.field==field)&(d.slot==slot)])
        score=validate(t,x,e,row,seed=20261215+j if selected or row.eligible else None)
        results.append(dict(field=field,slot=slot,sample=row["sample"],name=row["name"],
            eligible=row.eligible,selected=selected,**score))
    v=pd.DataFrame(results)
    v.to_csv(ROOT/"late_levels.csv",index=False,float_format="%.14g",lineterminator="\n")
    print(v.groupby("sample").agg(total=("field","size"),usable=("coverage","sum"),
                        predicted=("selected","sum"),consistent=("consistent","sum")).to_string())
    print(v[v.selected].to_string(index=False))

if __name__=="__main__":
    if "--late" in sys.argv:test()
    else:learn()
