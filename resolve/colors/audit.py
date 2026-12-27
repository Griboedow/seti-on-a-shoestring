"""One-scan sensitivity of the image and catalog claims on matched samples."""
from compare import ROOT,PRE,FRAMES,score,selected,tables,np,pd,TARGET
from model import PEAK


def harmonic(q,band,run):
    values=q.flux.to_numpy()
    a=2*np.pi*(q.phase.to_numpy()-(PEAK[run] if band==2 else .97105589))
    x=np.c_[np.ones(len(a)),np.cos(a),np.sin(a)]
    wt=1/q.err.to_numpy()
    estimates=[]
    for i in range(-1,len(q)):
        w=wt*(np.arange(len(q))!=i)
        estimates.append(np.linalg.lstsq(x*w[:,None],values*w,rcond=None)[0])
    c,u,v=np.array(estimates).T
    signed=u/c
    error=signed[1:].std()*np.sqrt(len(q)-1)
    return dict(n=len(q),signed=signed[0],free=np.hypot(u[0],v[0])/c[0],jack=error,
        first_three=signed[0]>max(.03,3*error) and min(signed[1:])>0)


def collapse(g):
    w=g.err.to_numpy()**-2
    return pd.Series(dict(flux=np.average(g.flux,weights=w),phase=np.average(g.phase,weights=w),
                          err=1/np.sqrt(w.sum())))


def mean_by_scan(g,weighted):
    if weighted:
        return pd.DataFrame([dict(scan_id=k,**collapse(z)) for k,z in g.groupby("scan_id")])
    return g.groupby("scan_id")[["flux","phase"]].mean().reset_index().assign(err=1.)


def audit():
    d2,d3=tables()
    w3=selected(d3,3.5,"filled").query("designation==@TARGET")
    v=FRAMES.merge(w3[["index","raw","frame","surface"]],left_index=True,right_on="index")
    w2=pd.read_csv(PRE/"points.csv").query('mode=="filled" and radius==3.5')
    w2=w2.merge(FRAMES.drop(columns="run"),left_on="index",right_index=True)
    cat=pd.read_csv(PRE.parents[1]/"phase/wise.csv").query(
        "source=='LHS1817' and quality and band in [2,3]")
    match=w2[["index","surface"]].merge(v,on="index",suffixes=("2","3"))
    common=match["scan_id"].unique()
    mono=[]
    for band,run in [(2,"four"),(2,"three"),(3,"four")]:
        cat1=cat[(cat.band==band)&(cat.run==run)].drop(columns="flux").rename(columns={"relative":"flux","error":"err"})
        direct=w2[w2.run==run] if band==2 else v
        for method,d in [("catalog",cat1),("image",direct.assign(flux=direct.surface)),
                         ("raw",direct.assign(flux=direct.raw))]:
            for sample in ["full","common"]:
                # September has no cross-band image sample. Use W2 retained scans.
                eligible=common if run=="four" else direct.scan_id.unique()
                use=d if sample=="full" else d[d.scan_id.isin(eligible)]
                z=mean_by_scan(use,method=="catalog")
                for omit in ["none",*z.scan_id.unique()]:
                    result=harmonic(z[z.scan_id!=omit],band,run)
                    mono.append(dict(band=band,run=run,source=method,sample=sample,
                                     omit=omit,**result))
    h=pd.DataFrame(mono)
    h.to_csv(ROOT/"single_band.csv",index=False,float_format="%.10g")
    print(h[h.omit!="none"].groupby(["run","band","source","sample"]).agg(
        signed_min=("signed","min"),free_min=("free","min"),free_max=("free","max"),
        three=("first_three","sum")).round(4).to_string())
    both=cat[cat.run=="four"].pivot(index=["scan_id","frame_num"],columns="band",
                                    values="relative").dropna().reset_index()
    data={"catalog":both.rename(columns={2:"a",3:"b"}),
          "catalog_common":both[both.scan_id.isin(common)].rename(columns={2:"a",3:"b"})}
    for key in ["surface3","frame","raw"]:
        data[key]=match.rename(columns={"surface2":"a",key:"b"})
    pairs=[]
    for method,g in data.items():
        z=g.groupby("scan_id")[["a","b"]].mean()
        for omit in ["none",*z.index]:
            q=z[z.index!=omit]
            f,g1,c=score(q.a.values,q.b.values)
            pairs.append(dict(method=method,omit=omit,n=len(q),twice=f,once=g1,r=c))
    p=pd.DataFrame(pairs)
    p.to_csv(ROOT/"omissions.csv",index=False,float_format="%.10g")
    print(p[p.omit.isin(["none","02766a"])].round(4).to_string(index=False))
    print("repeat fractional differences")
    rep=match[match.scan_id=="02773a"][["surface2","surface3","frame","raw"]]
    print(rep.diff().iloc[-1]/rep.mean())


if __name__=="__main__":
    audit()
