"""Stress-test scan ordering and detector position for the two main examples."""
import numpy as np
import pandas as pd
from analyze import CACHE, ROOT, matched, load_data, paired, orbital, design, random, write


def block_test(block, name):
    args = matched(block)
    phi, y2, e2, y3, e3 = args
    # matched() sorts by scan identifier, chronological within the cryogenic survey.
    order = block[block.band==2].sort_values("scan_id")
    assert np.all(np.diff(order.bjd)>0) and len(phi)%2==0
    score = paired(*args)["score"]
    m = len(phi)//2
    if m == 6:
        import itertools
        perms = np.asarray(list(itertools.permutations(range(m))))
    else:
        rng = random((name,"block"))
        perms = np.argsort(rng.random((9999,m)),axis=1)
    ix = np.stack([2*perms,2*perms+1],axis=2).reshape(len(perms),-1)
    scores = paired(phi,y2[ix],e2[ix],y3[ix],e3[ix])["score"]
    count = (scores >= score - 1e-12).sum()
    return dict(name=name,pairs=m,trials=len(perms),exact=m==6,score=score,
                pair_order_p=count/len(perms) if m==6 else (count+1)/(len(perms)+1))


def plane_test(block, frames, name, band):
    g = block[block.band==band].sort_values("mjd")
    f = frames[(frames.name==name) & (frames.band==band) & frames.good &
               frames.scan_id.isin(g.scan_id)].copy()
    f["weight"] = f.e_mJy**-2
    for k in ("x","y"):
        f[k] *= f.weight
    sums = f.groupby("scan_id")[["x","y","weight"]].sum().loc[g.scan_id]
    pos = sums[["x","y"]].values / sums.weight.values[:,None]
    pos = (pos-pos.mean(axis=0))/pos.std(axis=0)
    y, e = g.y_mJy.to_numpy(), g.e_mJy.to_numpy()
    phi = orbital(g.bjd.values,g.period.iloc[0])
    x = design(phi)

    def wls(a):
        u = a/e[:,None]
        b = np.linalg.lstsq(u,y/e,rcond=None)[0]
        # Leave-one-scan-out residual from the weighted linear hat matrix.
        leverage = np.diag(u @ np.linalg.pinv(u))
        return b, np.sqrt(np.mean(((y-a@b)/e/(1-leverage))**2))

    base, orbit = wls(x)
    _, plane = wls(np.column_stack([np.ones(len(g)),pos]))
    joint, both = wls(np.column_stack([x,pos]))
    return dict(name=name, band=band, n=len(g), frac=np.linalg.norm(base[1:3])/base[0],
                with_plane=np.linalg.norm(joint[1:3])/joint[0],
                peak=np.arctan2(base[2],base[1])/(2*np.pi)%1,
                with_plane_peak=np.arctan2(joint[2],joint[1])/(2*np.pi)%1,
                orbit_cv=orbit, plane_cv=plane, both_cv=both)


def main():
    _,v = load_data()
    frames = pd.read_csv(CACHE / "frames_four.csv",dtype={"scan_id":str})
    blocks, fitted = [], []
    for name in ("LHS 1817","AM Her"):
        q = v[(v.name==name)&(v.run=="four")&(v.season==1)]
        blocks.append(block_test(q, name))
        fitted.extend(plane_test(q,frames,name,j) for j in (1,2,3,4))
    write(pd.DataFrame(blocks),"blocks.csv")
    write(pd.DataFrame(fitted),"detector.csv")
    print(pd.DataFrame(blocks).round(5).to_string(index=False))
    print(pd.DataFrame(fitted).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
