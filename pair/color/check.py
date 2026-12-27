"""Recompute the control experiment by explicit weighted refits in both bands."""
import sys
import numpy as np
import pandas as pd
from fit import HERE, frames, scans


def cells(g):
    return 2*(g.visit.to_numpy()>=12).astype(int) + g.visit.to_numpy()%2


def check_tables(cap, typed):
    raw = pd.read_csv(HERE/"fits.csv.gz")
    raw = raw[raw.limit==cap]
    z = raw[raw.star==0]
    assert len(z)==21 and not z.visit.duplicated().any()
    tag = f"cap{cap:g}"
    scores = pd.read_csv(HERE/"mask_scores.csv").query("sample==@tag").set_index("band")
    stars = {}
    for i, g in raw.groupby("star"):
        ids = cells(g)
        n = np.bincount(ids,minlength=4)
        if min(n)<3:
            continue
        v = g[["w1","w2","w1sin","w2sin"]].to_numpy()
        means = np.array([v[ids==j].mean(axis=0) for j in range(4)])
        stars[i]=(v.mean(axis=0),means,n)
    for k,name in enumerate(("w1","w2","w1sin","w2sin")):
        field = [s[:,k].min() for i,(_,s,_) in stars.items() if i]
        row = scores.loc[name]
        assert len(field)==row.total
        assert np.isclose(stars[0][0][k],row["mean"])
        assert sum(field>=stars[0][1][:,k].min())==row["ge"]
    q=stars[0][1][:,1]
    pool = {i:s[:,0].min() for i,(_,s,_) in stars.items() if i}
    if typed is None:
        return
    z=scans(typed[typed.w1sat<=cap])
    ix = raw.set_index(["star","visit"])
    refit={}
    for key,g in z.groupby(["star","visit"]):
        if key not in ix.index or key[0] not in stars:
            continue
        visit = key[1]
        a = 2*np.pi*g.phase.to_numpy()
        X=np.array([np.ones(len(g)),np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a)]).T
        for band in ("w2","w1"):
            normal=X.T*g[band].to_numpy()
            y=(g[band+"f"]/g[band]).to_numpy()
            b=np.linalg.solve(normal@X,normal@y)
            np.testing.assert_allclose(b[1:3]/b[0],ix.loc[key,[band,band+"sin"]],atol=1.e-10)
        value=q[2*int(visit>=12)+visit%2]
        adds=np.column_stack([X[:,1]*f for f in (0.,.5,1.,2.)]+[X[:,3]])
        test=np.linalg.solve(normal@X,normal@(y[:,None]+adds*b[0]*value))
        refit[key]=test[1]/test[0]
    recovered=[]
    for i in pool:
        a=np.array([refit[i,v] for v in raw.loc[raw.star==i,"visit"]])
        ids=cells(raw[raw.star==i])
        weakest=np.array([a[ids==j].mean(axis=0) for j in range(4)]).min(axis=0)
        ratios=a.mean(axis=0)/stars[0][0][1]
        other=[s for j,s in pool.items() if j!=i]
        ge=np.array([sum(v>=m for v in other) for m in weakest])
        ok=(weakest>0)&(ge<.01*len(other))&(ratios>=.5)&(ratios<=1.5)&(min(q)>0)
        recovered.append(ok)
    r=pd.read_csv(HERE/"mask_injections.csv").query("sample==@tag")
    np.testing.assert_array_equal(np.sum(recovered,axis=0),r.other_gates)
    np.testing.assert_array_equal(np.sum(recovered,axis=0)*(len(pool)>100),r.passes)
    print("Explicit injections verified for",len(pool),"controls at",cap)


if __name__=="__main__":
    data=frames() if "--raw" in sys.argv else None
    d=pd.read_csv(HERE/"target.csv")
    z=d[d.limit==.07]
    assert (z.scans.sum(),z.frames.sum(),z.sat.sum())==(267,285,135)
    for cap in [.07,.1]:
        check_tables(cap,data)
    print("Target counts and rank checks passed")
