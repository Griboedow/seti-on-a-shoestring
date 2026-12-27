"""Offline cross-checks from saved native pixels and scan fluxes. No analysis imports."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
LABELS = ["early_even","early_odd","late_even","late_odd"]
BITS = [0,1,2,3,4,5,6,9,10,11,12,13,14,15,16,17,18,19,21,23,24,26,27,28,30]


def read(name):
    return pd.read_csv(ROOT / name)


def check(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-9,atol=2e-11)


def inputs():
    frames, pixels, flags = map(read,["frames.csv","pixels.csv.gz","flags.csv"])
    images = read("images.csv.gz").set_index("name")
    assert len(images)==620 and images.index.is_unique and images.sha256.is_unique
    old = read("../visit/images.csv").set_index("name")
    assert old.sha256.equals(images.loc[old.index,"sha256"])
    oldmap = read("../visit/target.csv").query("mode=='core' and radius==3.5")
    stamps = read("../visit/stamps.csv.gz")
    rejected = {key:set() for key in ["nearest","r10","r15","r20"]}
    overlap = set()
    for i, g in pixels.groupby("frame"):
        f = frames.iloc[i]
        prefix = f"{f.scan_id}{f.frame_num:03d}-w2-"
        assert all(prefix+n in images.index for n in ("int-1b.fits","msk-1b.fits.gz"))
        d2 = (g.x-g.x0)**2 + (g.y-g.y0)**2
        bad = [any(row.mask & (1<<k) for k in BITS) or not np.isfinite(row.value)
               for row in g.itertuples()]
        hit = np.array([bad[np.argmin(d2)]]+
                       [any(d2[bad]<=r*r) for r in [1,1.5,2]])
        for key, value in zip(rejected,hit):
            assert value==flags.loc[i,key]
            if value:
                rejected[key].add(f.scan_id)
        other = oldmap[(oldmap.scan_id==f.scan_id)&(oldmap.frame_num==f.frame_num)]
        if len(other):
            j = other.iloc[0]["index"]
            overlap.add(j)
            tile = stamps[stamps["index"]==j]
            tile = tile[(abs(tile.dx)<3.5)&(abs(tile.dy)<3.5)]
            np.testing.assert_allclose(tile.dx,g.x-g.x0,atol=1e-5)
            np.testing.assert_allclose(tile.dy,g.y-g.y0,atol=1e-5)
            np.testing.assert_equal(tile["mask"].values,g["mask"].values)
            np.testing.assert_equal(tile.bad.values,bad)
    assert len(overlap)==13 and pixels.frame.nunique()==len(frames)==310
    scans = read("scans.csv").set_index("scan_id")
    original = read("../../floor/target.csv").query("run=='neo'").set_index("scan_id")
    assert scans.verified.all() and len(scans)==len(original)==289
    check(scans[["mjd","phase","y","w"]],original.loc[scans.index,["mjd","phase","y","w"]])
    for key, ids in rejected.items():
        assert set(scans.index[scans[key]])==ids
    check(scans.visit,scans.mjd.diff().gt(10).cumsum()+2)
    check(scans.cell,np.where(scans.visit>11,2,0)+scans.visit%2)
    print("All 310 frames, 289 scans and 13 previous stamps match")
    return scans


def qr(x,w):
    q,r = np.linalg.qr(x*np.sqrt(w[:,None]))
    return np.linalg.solve(r,q.T)*np.sqrt(w)


def direct(g):
    theta = 2*np.pi*(g.phase.values-zero)
    x = np.column_stack([np.cos(theta),np.sin(theta),np.cos(2*theta),np.sin(2*theta)])
    return x,g.flux.to_numpy(),g.wt.to_numpy()


def project_visits(d, v, parts):
    for i,g in d.groupby("visit"):
        x,f,w = direct(g)
        x = np.column_stack([np.ones(len(g)),x])
        use = ~g.reject.values
        assert use.sum()==v.at[i,"n"]
        A = x[use]*np.sqrt(w[use,None])
        ok = use.sum()>=8 and np.linalg.cond(A)<=10
        assert ok==v.at[i,"eligible"]
        if ok:
            b = qr(x[use],w[use]) @ f[use]
            check([b[0],*(b[1:3]/b[0])],v.loc[i,["mean","cosine","sine"]].values.astype(float))
        level = np.average(f[use],weights=w[use])
        M = qr(x,w)
        full = M @ f
        repl = M @ np.where(use,f,level)
        check([full[1]/full[0],repl[1]/repl[0],repl[1]/full[0],
               (full[1]-repl[1])/full[0]],parts.loc[i,["full","replaced","kept","flagged"]].values.astype(float))


def pool(g,amp=0.,draws=None):
    x,f,w = direct(g)
    indicators = pd.get_dummies(g.visit,dtype=float).values
    counts = indicators.T @ w
    mu = indicators @ ((indicators.T @ (f*w))/counts)
    if draws is None:
        return (qr(np.c_[x,indicators],w*mu**2) @ (f/mu))[:2]
    base = mu*(1+amp*x[:,0])
    new_mu = indicators @ ((indicators.T @ (base*w))/counts)
    trial = base[:,None]+(f-mu)[:,None]*draws[g.visit.values-2]
    return qr(np.c_[x,indicators],w*new_mu**2)[0] @ (trial/new_mu[:,None])


if __name__=="__main__":
    d = inputs()
    zero = read("../../epoch/fits.csv").query("mode=='joint' and band=='rv' and not elliptic").combined_W2.item()
    v = read("visits.csv").set_index(["cut","field","visit"]).sort_index()
    a = read("contributions.csv").set_index(["cut","field","visit"]).sort_index()
    p = read("pooled.csv").set_index(["cut","field","group"]).sort_index()
    scores = read("scores.csv").set_index(["cut","field","term"]).sort_index()
    old = read("../../five/remnant/calibration.csv").set_index("method")
    for (cut,field), g in v.groupby(level=[0,1]):
        k = (cut,field)
        z = d[d.visit!=5].copy() if cut.endswith("2015") else d.copy()
        z["reject"] = False if cut=="none" else z[cut.split("_")[0]]
        scale = z["all"] if field else 1.
        z["flux"],z["wt"] = z.y/scale,z.w*scale**2
        project_visits(z,v.loc[k],a.loc[k])
        u = z[~z.reject]
        point = scores.loc[k+("cosine",)]
        eligible = g[g.eligible]
        check([eligible.loc[eligible.cell==j,"cosine"].mean() for j in range(4)],
              point[LABELS].to_numpy(float))
        if cut=="none":
            check(point[LABELS].to_numpy(float),old.loc["all" if field else "raw",LABELS].to_numpy(float))
        for j,label in enumerate(LABELS+["all"]):
            s = u if j==4 else u[u.cell==j]
            row = p.loc[k+(label,)]
            check(pool(s),[row.cosine,row.sine])
            if cut=="r15":
                omitted = [pool(s[s.visit!=i])[0] for i in s.visit.unique()]
                check([min(omitted),max(omitted)],[row.delete_min,row.delete_max])
        if cut=="r15":
            draws = np.random.default_rng(63976).choice([-1.,1.],size=(4096,21)).T
            for r in read("injections.csv").query("cut=='r15' and field==@field").itertuples():
                result = np.min([pool(s,r.added,draws) for _,s in u.groupby("cell")],axis=0)
                assert np.sum(result>0)==r.positive
                check(np.median(result),r.median)
    print("QR fits agree for all mask choices, pooled projections, and contributions.")
    print("Primary leave-one-visit fits and 8 sets of 4096 injections match.")
