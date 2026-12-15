"""Search multiple Kepler stars for identical repeating non-sinusoidal depth patterns.

All discovery ranks, relative phase offsets and pattern lengths use earlier events only.
Later times and catalog quality flags are used to set minimum sampling coverage.
Run with Python 3, numpy and pandas, in this directory after get_data.py.
"""
import gzip, io, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd

LENGTHS=(7,11,13,17,19)
SPLIT=790. # BJD - 2454900
N_PAIRS=10
SEED=25992016
THETA_MIN=.2 # degrees
MIN_RATIO=1.1
MIN_COVERAGE=3

def table(name):
    with gzip.open(name+".tsv.gz","rt") as file:
        txt="".join(line for line in file if not line.startswith("#") and line.strip())
    return pd.read_csv(io.StringIO(txt),sep="\t",skipinitialspace=True,skiprows=[1,2])

def load():
    t=table("timing")
    k=pd.read_csv("koi.csv.gz")
    k["KOI"]=k.kepoi_name.str[1:].astype(float)
    meta=t.merge(k,how="left",on="KOI",validate="1:1").set_index("KOI")
    e=table("events")
    d=e.loc[e.TDV.notna() & (e.TPV!=10.) & (e.e_TPV<1.) & (e.Out==0) & (e.Over==0)].copy()
    assert not d.duplicated(["KOI","N"]).any()
    assert (meta.loc[d.KOI].kepid==meta.loc[d.KOI].KIC).all()
    stats={"all_rows":len(e),"rows_with_duration_depth":int(e.TDV.notna().sum()),"KOIs_with_duration_depth":int(e.loc[e.TDV.notna(),"KOI"].nunique()),"rows_clean":len(d)}
    raw={}
    for koi,df in d.groupby("KOI"):
        raw[koi]=[]
        for s in [df.loc[df.tn<SPLIT],df.loc[df.tn>=SPLIT]]:
            raw[koi].append((s.N.to_numpy(),s.tn.to_numpy(),s.TPV.to_numpy(),s.TDV.to_numpy(),s["O-C"].to_numpy()))
    return raw,meta,stats

def coverage(raw,length):
    return [k for k in raw if all(len(x[0])>=MIN_COVERAGE*length and np.bincount(x[0]%length,minlength=length).min()>=MIN_COVERAGE for x in raw[k])]

def detrend(t,y):
    # Approximate Kepler quarter-length bins. Never share measurements across the split.
    labels=((t-53.)//90.).astype(int)
    a=y.astype(float).copy()
    mid=np.median(a)
    for label in np.unique(labels):
        mask=(labels==label)
        a[mask]-=np.median(a[mask]) if mask.sum()>=6 else mid
    scale=1.4826*np.median(np.abs(a-np.median(a)))
    if scale<=0:scale=max(1e-12,np.std(a))
    return np.clip(a/scale,-5.,5.),scale

def project(v):
    phase=np.arange(len(v))*2*np.pi/len(v)
    # The constant and the cycle's first Fourier harmonic are excluded.
    return v-v.mean()-2*np.mean(v*np.cos(phase))*np.cos(phase)-2*np.mean(v*np.sin(phase))*np.sin(phase)

def profile(n,y,length):
    counts=np.bincount(n%length,minlength=length)
    avg=np.bincount(n%length,weights=y,minlength=length)/counts
    # Overall weight only, avoids phase-dependent rescaling of the recovered shape.
    return project(avg)*np.sqrt(length/np.sum(1./counts))

def normalize(x):
    return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1.e-12)

def prepare(raw,meta):
    sets={}
    for length in LENGTHS:
        keys=coverage(raw,length)
        m=meta.loc[keys]
        ra,dec=np.deg2rad(m.ra.to_numpy()),np.deg2rad(m.dec.to_numpy())
        pos=np.column_stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
        p=m.Per.to_numpy()
        valid=(pos@pos.T<np.cos(np.deg2rad(THETA_MIN))) & (np.abs(np.log(p[:,None]/p))>np.log(MIN_RATIO))
        valid &= (m.KIC.to_numpy()[:,None]!=m.KIC.to_numpy())
        sets[length]=(keys,valid)
    return sets

def make_profiles(raw,sets,stage,variable=2):
    needed=sorted(set(k for keys,_ in sets.values() for k in keys))
    clean={}
    for k in needed:
        data=raw[k][stage]
        clean[k]=(data[0],detrend(data[1],data[variable])[0])
    return {length:np.array([profile(*clean[k],length) for k in keys]) for length,(keys,_) in sets.items()}

def discover(train,sets,meta):
    candidates=[]
    for length,(keys,valid) in sets.items():
        a=train[length]
        norm=np.linalg.norm(a,axis=1)
        u=normalize(a)
        # Match both amplitude and shape, with one cyclic lag chosen using training only.
        cc=np.stack([u@np.roll(u,s,axis=1).T for s in range(length)])
        shift=cc.argmax(axis=0)
        corr=cc.max(axis=0)
        score=corr*np.minimum(norm[:,None],norm[None,:])
        i,j=np.where(np.triu(valid,1))
        for q in np.argsort(-score[i,j],kind="stable")[:500]:
            l,r=int(i[q]),int(j[q])
            candidates.append((float(score[l,r]),length,l,r,int(shift[l,r]),float(corr[l,r])))
    chosen=[]
    used=set()
    for c in sorted(candidates,reverse=True):
        score,length,l,r,shift,rho=c
        keys=sets[length][0]
        pair=[int(meta.at[keys[i],"KIC"]) for i in [l,r]]
        if used.intersection(pair):continue
        used.update(pair)
        chosen.append(c)
        if len(chosen)==N_PAIRS:break
    assert len(chosen)==N_PAIRS
    return chosen

def validate(train,test,chosen):
    result=[]
    nulls=[]
    for score,length,l,r,shift,rho in chosen:
        a,b=normalize(train[length][[l,r]])
        u,v=normalize(test[length][[l,r]])
        b=np.roll(b,shift)
        v=np.roll(v,shift)
        observed=np.array([a@u,b@u,a@v,b@v])
        # Every early profile must generalize to both late profiles, using a fixed alignment.
        test_stat=observed.min()
        rot_u=np.array([np.roll(u,j) for j in range(length)])
        rot_v=np.array([np.roll(v,j) for j in range(length)])
        qa=np.minimum(rot_u@a,rot_u@b)
        qb=np.minimum(rot_v@a,rot_v@b)
        null=np.minimum(qa[:,None],qb[None,:]).ravel()
        assert np.isclose(null[0],test_stat)
        result.append(dict(r_train=rho,r_Atrain_Atest=observed[0],r_Btrain_Atest=observed[1],r_Atrain_Btest=observed[2],r_Btrain_Btest=observed[3],r_test_test=u@v,min_r=test_stat,p_phase_pair=np.mean(null>=test_stat-1e-12)))
        nulls.append(null)
    for rec in result:
        rec["p_phase_family"]=1.-np.prod([np.mean(dist<rec["min_r"]-1e-12) for dist in nulls])
    return result

def summarize(meta,sets,chosen):
    out=[]
    for rank,(score,length,l,r,shift,rho) in enumerate(chosen,1):
        keys=sets[length][0]
        rec={"rank":rank,"length":length,"roll_B_by":shift,"discovery_score":score}
        for label,i in zip("AB",[l,r]):
            k=keys[i]
            rec["KOI_"+label]=f"{k:.2f}"
            for field in ["KIC","kepler_name","koi_disposition","Per"]:
                rec[field+"_"+label]=meta.at[k,field]
        out.append(rec)
    return pd.DataFrame(out)

def run():
    raw,meta,stats=load()
    sets=prepare(raw,meta)
    keys=sorted(set(k for kk,_ in sets.values() for k in kk))
    stats.update({"KOIs_eligible":len(keys),"stars_eligible":int(meta.loc[keys].KIC.nunique()),"dispositions":meta.loc[keys].koi_disposition.value_counts().to_dict(),"rows_eligible":sum(len(s[0]) for k in keys for s in raw[k]),"train_rows":sum(len(raw[k][0][0]) for k in keys),"test_rows":sum(len(raw[k][1][0]) for k in keys),"lengths":{length:{"n_KOIs":len(kk),"pairs":int(np.triu(valid,1).sum())} for length,(kk,valid) in sets.items()},"shifted_pair_tests":sum(int(np.triu(valid,1).sum())*length for length,(kk,valid) in sets.items())})
    train=make_profiles(raw,sets,0)
    chosen=discover(train,sets,meta)
    selection=summarize(meta,sets,chosen)
    selection.to_csv("selection.csv",index=False)
    stats["selection_sha256"]=hashlib.sha256(Path("selection.csv").read_bytes()).hexdigest()
    test=make_profiles(raw,sets,1)
    results=pd.concat([selection,pd.DataFrame(validate(train,test,chosen))],axis=1)
    for label,var in [("duration",3),("time",4)]:
        check=validate(train,make_profiles(raw,sets,1,var),chosen)
        results["min_r_"+label]=[x["min_r"] for x in check]
    results.to_csv("validation.csv",index=False,float_format="%.8g")
    stats["best_min_r"]=float(results.min_r.max())
    stats["p_phase_family"]=float(results.p_phase_family.min())
    stats["four_positive"]=int((results.min_r>0).sum())
    Path("summary.json").write_text(json.dumps(stats,indent=2))
    print(json.dumps(stats,indent=2))
    print(results.round(3).to_string(index=False))
    ph=[]
    for rank,(_,length,l,r,shift,_) in enumerate(chosen,1):
        for j in range(length):
            row=dict(rank=rank,phase=j)
            for name,group in [("early",train),("late",test)]:
                a,b=normalize(group[length][[l,r]])
                row[name+"_A"]=a[j]
                row[name+"_B"]=np.roll(b,shift)[j]
            ph.append(row)
    pd.DataFrame(ph).to_csv("profiles.csv",index=False,float_format="%.9g")

if __name__=="__main__":
    run()
