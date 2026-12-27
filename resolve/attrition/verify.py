"""Offline cross-check of stamps, profile-fit aggregation, slopes, ranks and injections."""
from pathlib import Path
import math
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ZERO = pd.read_csv(ROOT/"../../epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()


def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1.e-8,atol=2.e-10)


def inspect():
    frames = pd.read_csv(ROOT/"frames.csv.gz")
    masks = pd.read_csv(ROOT/"masks.csv.gz").set_index("name")
    tiles = pd.read_csv(ROOT/"tiles.csv.gz").set_index("row")
    assert set(frames.loc[tiles.index,"name"])<=set(masks.index)
    levels = ["nearest","r10","r15","r20"]
    bad = []
    bits = [0,1,2,3,4,5,6,9,10,11,12,13,14,15,16,17,18,19,21,23,24,26,27,28,30]
    veto = sum(1<<k for k in bits)
    for r in tiles.itertuples():
        hits = [i for i,n in enumerate(r.tile.split()) if int(n)&veto]
        dist = min([math.hypot(round(r.x)+i%5-2-r.x,round(r.y)+i//5-2-r.y)
                    for i in hits],default=math.inf)
        bad.append([12 in hits,dist<=1,dist<=1.5,dist<=2])
    marked = frames.join(pd.DataFrame(bad,columns=levels,index=tiles.index))
    f = 171787*np.exp(-np.log(10)*.4*marked.w2mpro)
    w = (.4*np.log(10)*f*marked.w2sigmpro)**-2
    table = pd.read_csv(ROOT/"scans.csv.gz")
    new = marked.assign(w=w,wy=w*f).groupby(["star","scan_id"]).agg(
        {**{k:"sum" for k in levels},"w":"sum","wy":"sum"})
    complete = marked.nearest.notna().groupby([marked.star,marked.scan_id]).all()
    ref = table.set_index(["star","scan_id"]).sort_index()
    new = new[complete]
    assert new.index.equals(ref.index)
    for k in levels:
        np.testing.assert_array_equal(new[k].values>0,ref[k].values)
    close(new.w,ref.w)
    close(new.wy/new.w,ref.y)
    print("Verified",len(tiles),"stamps and",len(table),"scans")
    return table


def fit(g,amp=0,mode=1):
    phi = (g.phase.to_numpy()-ZERO)*2*np.pi
    w = g.w.to_numpy()
    single = np.column_stack([np.cos(phi),np.sin(phi),np.cos(phi*2),np.sin(phi*2)])
    visits = pd.get_dummies(g.visit,dtype=float).to_numpy()
    y = g.y.to_numpy()+amp*g.level.to_numpy()*np.cos(mode*phi)
    mu = visits @ ((visits.T@(w*y))/(visits.T@w))
    x = np.c_[single,visits]*(np.sqrt(w)*mu)[:,None]
    q,r = np.linalg.qr(x)
    return np.linalg.solve(r,q.T@(np.sqrt(w)*y))[:2]


if __name__=="__main__":
    d = inspect()
    fits = pd.read_csv(ROOT/"fits.csv")
    ranks = pd.read_csv(ROOT/"ranks.csv").query("sample=='common'").set_index("cut")
    previous = pd.read_csv(ROOT/"../remnant/pooled.csv").query(
        "not field and group=='all'").set_index("cut")
    power = pd.read_csv(ROOT/"power.csv")
    for cut,row in ranks.iterrows():
        z = d[~d[cut]]
        target = z[z.star==0]
        check = fits[(fits.cut==cut)&fits.common]
        for star,f in check.set_index("star").iterrows():
            g = z[z.star==star]
            close(fit(g),[f.cosine,f.sine])
            for name,amp,mode in [("added6",.006,1),("added10",.01,1),("second",.01,2)]:
                close(fit(g,amp,mode)[0],f[name])
            if f.paired:
                close(fit(g[g.scan_id.isin(target.scan_id)])[0],f.control)
                close(fit(target[target.scan_id.isin(g.scan_id)])[0],f.target)
        controls = check[check.star>0]
        close(row.target,previous.loc[cut,"cosine"])
        assert len(controls)==row.controls and (controls.cosine>=check.loc[check.star==0,"cosine"].item()).sum()==row.at_least
        assert sum(controls.paired&(controls.target>controls.control))==row.paired_wins
        for test in power[power.cut==cut].itertuples():
            count = 0
            for star,g in controls.set_index("star").iterrows():
                refs = controls.loc[controls.star!=star,"cosine"]
                count += int(g[test.trial]>0 and 20*(refs>=g[test.trial]).sum()<=len(refs))
            assert count==test.passed
    print("Direct QR fits for the common stars agree, including paired and injected results.")
