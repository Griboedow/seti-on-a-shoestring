"""Cross-band and field diagnostics for three frozen two-level predictions."""
from levels import *

def stats(g):
    high=g.high.to_numpy()
    counts={"high":int(np.sum(high)),"low":int(np.sum(~high))}
    if min(counts.values())<3:return counts
    for band in [1,2]:
        y=g[f"f{band}"].to_numpy()
        w=g[f"e{band}"].to_numpy()**-2
        diff=np.average(y[high],weights=w[high])-np.average(y[~high],weights=w[~high])
        counts[f"d{band}"]=diff
        counts[f"err{band}"]=np.sqrt(1./w[high].sum()+1./w[~high].sum())
        counts[f"fraction{band}"]=diff/np.mean(y)
    for k in ["x","y","correction1","correction2"]:
        counts["delta_"+k]=g.loc[high,k].mean()-g.loc[~high,k].mean()
    return counts

def inspect():
    prior=pd.read_csv(ROOT/"predictions.csv")
    v=pd.read_csv(ROOT/"late_visits.csv")
    rec=[]
    for p in prior.itertuples():
        g=v[v.field==p.field].copy()
        t=g[g.slot==0].set_index("visit")
        label=t.f2>(p.hi2+p.lo2)/2
        g=g[g.visit.isin(t.index)].copy()
        g["high"]=g.visit.map(label).astype(bool)
        for slot,grp in g.groupby("slot"):
            r=dict(field=p.field,slot=slot,**stats(grp))
            rec.append(r)
    table=pd.DataFrame(rec)
    table.to_csv(ROOT/"diagnostics.csv",index=False,float_format="%.11g",lineterminator="\n")
    for field,a in table.groupby("field"):
        print(field,a[a.slot==0].round(5).to_string(index=False))
        print("W1 field fractions",a[a.slot>0].fraction1.agg(["count","median","min","max"]).round(4).to_dict())

if __name__=="__main__":inspect()
