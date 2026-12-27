"""Score paired fits. Default to the offline comparisons. --full uses raw mask fits."""
from fit import np, pd, HERE, FIELD, PROJECT, fit
import sys

clock = pd.read_csv(PROJECT/"epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").iloc[0]


def paired():
    t = pd.read_csv(PROJECT/"phase/neowise.csv")
    t = t[~t.mjd.between(60492,60523,inclusive="left") & (t.mjd>=56658)].copy()
    f = ["source","season","scan_id","frame_num","mjd","bjd"]
    a = t[t.band==1].merge(t[t.band==2],on=f,suffixes=("1","2"),validate="one_to_one")
    for k in ("1","2"):
        a["w"+k] = a["error"+k]**-2
        a["w"+k+"f"] = a["relative"+k]*a["w"+k]
    z = a.groupby(f[:3]).agg(w1=("w1","sum"),w2=("w2","sum"),w1f=("w1f","sum"),
                           w2f=("w2f","sum"),bjd=("bjd","mean"),n=("mjd","size")).reset_index()
    z["phase"] = ((z.bjd-clock.epoch)/clock.period-clock.combined_W2)%1
    z["saturated"] = np.nan
    out = []
    for (name,season),g in z.groupby(f[:2]):
        row = fit(g)
        if row:
            del row["sat"]
            out.append(dict(star=["LHS1817","ref1","ref2"].index(name),visit=season+1,**row))
    return pd.DataFrame(out)


def common_visits():
    parts = []
    for band,folder in [("w1","losscolour"),("w2","floor")]:
        d = pd.read_csv(PROJECT/folder/"fits.csv").query("run == 'neo'").copy()
        p = clock.combined_W2*2*np.pi
        d[band] = (d.cosine*np.cos(p)+d.sine*np.sin(p))/d["mean"]
        d[band+"sin"] = (d.sine*np.cos(p)-d.cosine*np.sin(p))/d["mean"]
        parts.append(d[["star","visit",band,band+"sin"]])
    return parts[0].merge(parts[1],on=["star","visit"],validate="one_to_one")


def summarize(tag,z,output,counts,trials):
    z=z.copy()
    z["group"] = (z.visit>=12).astype(int)*2+z.visit%2
    n = z.groupby(["star","group"]).size().unstack().reindex(columns=range(4)).fillna(0)
    if 0 not in n.index:
        print(tag,"no target visits")
        return
    valid = n.index[n.min(axis=1)>=3]
    counts.append(dict(sample=tag,stars=len(valid),visits=sum(z.star==0),
                       cells=" ".join(map(str,n.loc[0].astype(int)))))
    if 0 not in valid:
        return
    bands=["w1","w2","w1sin","w2sin"]
    M = z.groupby(["star","group"])[bands].mean().loc[valid].unstack()
    W = z.groupby("star")[bands].mean().loc[valid]
    q = M.w2.loc[0].to_numpy()
    print(tag,len(valid),M.loc[0].round(5).to_dict(),W.loc[0].to_dict())
    for name in bands:
        scores=M[name].min(axis=1)
        controls=scores.drop(0)
        close=FIELD.loc[(FIELD.w1mpro-7.98).abs()<=.2,"star"]
        near=controls[controls.index.isin(close)]
        row=dict(sample=tag,band=name,mean=W.loc[0,name],score=scores[0],
                 ge=sum(controls>=scores[0]),total=len(controls),
                 near_ge=sum(near>=scores[0]),near_n=len(near))
        row.update({f"cell{i}":x for i,x in enumerate(M[name].loc[0])})
        output.append(row)
    if len(valid)<=2 or tag in ("visits","paired"):
        return
    ref=M.w1.drop(0).to_numpy()
    baseline=ref.min(axis=1)
    w2mean=W.loc[0,"w2"]
    for scale in (0,.5,1,2,"second"):
        # A full-rank linear fit recovers the first harmonic injection exactly.
        # fit.py tests both basis vectors at every matched scan design.
        delta=q*(0 if scale=="second" else scale)
        sim=(ref+delta).min(axis=1)
        ranks=(baseline[None,:]>=sim[:,None]).sum(axis=1)-(baseline>=sim)
        limit=(len(sim)-1)*.01
        ratio=(W.w1.drop(0).to_numpy()+n.loc[valid].drop(0).to_numpy()@delta/
               n.loc[valid].drop(0).sum(axis=1).to_numpy())/w2mean
        gates=(sim>0)&(ranks<limit)&(ratio>=.5)&(ratio<=1.5)&(q.min()>0)
        ok=gates & (len(sim)>100)
        trials.append(dict(sample=tag,scale=scale,n=len(sim),positive=sum(sim>0),
                           high=sum((sim>0)&(ranks<limit)),other_gates=sum(gates),passes=sum(ok)))


if __name__=="__main__":
    out,counts,trials=[],[],[]
    if "--full" in sys.argv:
        data=pd.read_csv(HERE/"fits.csv.gz")
        z=data[(data.star==0)&(data.limit==.07)]
        deletes=[]
        for i in z.visit:
            g=z[z.visit!=i].copy()
            g["cell"]=(g.visit>=12).astype(int)*2+g.visit%2
            m=g.groupby("cell")[["w1","w2"]].mean()
            deletes.append(dict(omit=i,w1=m.w1.min(),w2=m.w2.min(),ratio=g.w1.mean()/g.w2.mean()))
        pd.DataFrame(deletes).to_csv(HERE/"omit.csv",index=False,float_format="%.10g")
        for cap in [.07,0,.03,.10]:
            summarize(f"cap{cap:g}",data[data.limit==cap],out,counts,trials)
    else:
        z=paired()
        z.to_csv(HERE/"paired.csv",index=False,float_format="%.10g")
        summarize("paired",z,out,counts,trials)
        summarize("visits",common_visits(),out,counts,trials)
    prefix="mask_" if "--full" in sys.argv else ""
    for name,rows in [("scores",out),("counts",counts),("injections",trials)]:
        if not rows:
            continue
        pd.DataFrame(rows).to_csv(HERE/(prefix+name+".csv"),index=False,float_format="%.10g")
