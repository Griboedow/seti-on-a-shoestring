"""Catalog projections and between-star ranks using real NEOWISE masks."""
import numpy as np
import pandas as pd
from fetch import HERE, PREV, PROJECT, save

CUT = ["none","nearest","r10","r15","r20"]
ZERO = pd.read_csv(PROJECT/"epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()


def scans():
    f = pd.read_csv(HERE/"frames.csv.gz")
    t = pd.read_csv(HERE/"tiles.csv.gz").set_index("row")
    bits = np.array([s.split() for s in t.tile],dtype=np.int64)
    yy,xx = np.mgrid[-2:3,-2:3]
    radius = np.hypot((t.x.round()-t.x).values[:,None]+xx.ravel(),
                      (t.y.round()-t.y).values[:,None]+yy.ravel())
    flags = (bits & (1504706175 | (1<<26))) != 0
    dmin = np.min(np.where(flags,radius,np.inf),axis=1)
    t["nearest"] = flags[:,12]
    for cut,r in zip(CUT[2:],[1.,1.5,2.]):
        t[cut] = dmin<=r
    y = 171787*10**(-.4*f.w2mpro)
    w = (.4*np.log(10)*y*f.w2sigmpro)**-2
    f["checked"] = f.index.isin(t.index)
    joined = f.assign(w=w,wy=w*y).join(t[CUT[1:]])
    z = joined.groupby(["star","scan_id","visit","phase"]).agg(
        {**{k:"max" for k in CUT[1:]},"checked":"all","w":"sum","wy":"sum","mjd":"mean"}).reset_index()
    z = z[z.checked].copy().sort_values(["star","mjd"])
    z["y"] = z.wy/z.w
    groups = z.groupby(["star","visit"])
    z["level"] = groups.wy.transform("sum")/groups.w.transform("sum")
    z["none"] = False
    z["cell"] = z.visit%2+2*(z.visit>11)
    target = pd.read_csv(PREV/"scans.csv").set_index("scan_id")
    q = z[z.star==0].set_index("scan_id").loc[target.index]
    for col in CUT[1:]+["y","w","phase"]:
        np.testing.assert_allclose(q[col].astype(float),target[col].astype(float),atol=1.e-10)
    dates = z.mjd-z.scan_id.map(target.mjd)
    print("Largest timing offset relative to target scan means (s)",abs(dates).max()*86400)
    print("Missing stamps",len(f)-len(t),"target mask check agrees at all radii")
    save(z.drop(columns=["wy","checked"]),"scans.csv.gz")
    return z


def fit(g, trials=False):
    v,idx,n = np.unique(g.visit.values,return_inverse=True,return_counts=True)
    groups = np.bincount(g.cell,minlength=4)
    row = dict(n=len(g),visits=sum(n>=2),smallest=min(groups),eligible=False)
    if len(g)<5:
        return row
    phase = (g.phase.values-ZERO)*(2*np.pi)
    x = np.column_stack([np.cos(phase),np.sin(phase),np.cos(2*phase),np.sin(2*phase)])
    w = g.w.values
    def mean(y):
        return (np.bincount(idx,weights=y*w)/np.bincount(idx,weights=w))[idx]
    centered = x-np.column_stack([mean(col) for col in x.T])
    def estimate(y):
        mu = mean(y)
        D = centered*(np.sqrt(w)*mu)[:,None]
        b,_,rank,s = np.linalg.lstsq(D,(y-mu)*np.sqrt(w),rcond=None)
        return b, s[0]/s[3] if rank==4 else np.inf
    y = g.y.values
    b,c = estimate(y)
    ok = len(g)>=60 and row["visits"]>=14 and min(groups)>=8 and c<=10
    row.update(condition=c,eligible=ok,cosine=b[0],sine=b[1])
    if trials:
        for name,amp,col in [("added6",.006,0),("added10",.01,0),("second",.01,2)]:
            row[name] = estimate(y+amp*g.level.values*x[:,col])[0][0]
    return row


def fraction(t,field):
    return float((field<t).mean()) if len(field) else np.nan


def score(rows,subset,name,cut):
    g = rows.loc[subset]
    tar = rows.loc[0]
    paired = g[g.paired]
    higher = int((g.cosine>=tar.cosine).sum())
    return dict(cut=cut,sample=name,controls=len(g),target=tar.cosine,
                at_least=higher,percentile=fraction(tar.cosine,g.cosine),
                unusual=bool(len(g)>=20 and tar.cosine>0 and higher<=.05*len(g)),
                median=g.cosine.median(),q95=g.cosine.quantile(.95),
                sine=tar.sine,sine_rank=fraction(tar.sine,g.sine),
                drop=tar.drop_cos,drop_rank=fraction(tar.drop_cos,g.drop_cos),
                paired=len(paired),paired_wins=sum(paired.control<paired.target),
                paired_diff=(paired.target-paired.control).median())


def run():
    z = scans()
    meta = pd.read_csv(PROJECT/"floor/controls.csv").set_index("star")
    out = []
    for cut in CUT:
        clean = z[~z[cut].astype(bool)]
        target = clean[clean.star==0]
        for star,g in z.groupby("star"):
            d = g[~g[cut].astype(bool)]
            entry = fit(d,True)
            entry["eligible"] = bool(len(g)>=100 and entry["eligible"])
            entry.update(cut=cut,star=star,baseline=len(g),paired=False,
                         w2=meta.loc[star,"w2mpro"] if star else 7.8)
            if star and entry["eligible"]:
                use = set(d.scan_id)&set(target.scan_id)
                a,b = fit(d[d.scan_id.isin(use)]),fit(target[target.scan_id.isin(use)])
                entry.update(shared=len(use),paired=a["eligible"] and b["eligible"],
                             control=a.get("cosine"),target=b.get("cosine"))
            out.append(entry)
    rows = pd.DataFrame(out)
    rows["drop_cos"] = rows.star.map(rows.query("cut=='none'").set_index("star").cosine)-rows.cosine
    rows["common"] = rows.groupby("star").eligible.transform("all")
    rows.to_csv(HERE/"fits.csv",index=False,float_format="%.17g")
    summary, power = [],[]
    for cut in CUT:
        table = rows[rows.cut==cut].set_index("star")
        assert table.at[0,"eligible"]
        all_ids = table.index!=0
        common = all_ids & table.common
        for label,idx in [("common",common),("individual",all_ids & table.eligible),
                          ("similar",common & (abs(table.w2-7.8)<=.30000001))]:
            summary.append(score(table,idx,label,cut))
        controls = table.loc[common]
        for trial in ["cosine","added6","added10","second"]:
            passed = 0
            for star,r in controls.iterrows():
                refs = controls.drop(index=star).cosine
                passed += int(r[trial]>0 and fraction(r[trial],refs)>=.95)
            power.append(dict(cut=cut,trial=trial,controls=len(controls),
                              sufficient=len(controls)>=21,passed=passed,
                              shift=(controls[trial]-controls.cosine).median()))
    for name,data in [("ranks",summary),("power",power)]:
        result = pd.DataFrame(data)
        result.to_csv(HERE/(name+".csv"),index=False,float_format="%.17g")
        print(result.round(5).to_string(index=False))


if __name__=="__main__":
    run()
