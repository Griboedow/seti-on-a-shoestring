"""Fit visit-centered direct flux and matched catalog data at the frozen phase."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"detector"))
from model import calibrate

clock = pd.read_csv(ROOT.parents[1]/"epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").iloc[0]
scans = pd.read_csv(ROOT.parent/"remnant/scans.csv").rename(columns={"y":"catalog"})
frames = pd.read_csv(ROOT.parent/"remnant/frames.csv").reset_index()
labels = ["early_even","early_odd","late_even","late_odd"]
angles = np.arange(32)*2*np.pi/32


def prepare(data, radius, filled):
    key = f"corrected{radius}" if filled else f"sum{radius}"
    unit = f"unit{radius}" if filled else f"gain{radius}"
    good = data[data[key].notna()].assign(raw=data[key],response=data[unit])
    chunks = []
    for _,g in good.groupby("run"):
        out = calibrate(g.reset_index(drop=True))
        if out is not None:
            chunks.append(out[out.role!="cal"])
    if not chunks:
        return pd.DataFrame()
    out = pd.concat(chunks).merge(frames[["index","scan_id"]],on="index",validate="m:1")
    counts = out.groupby(["designation","role","w2mpro","scan_id"],as_index=False)
    mean = counts[["raw","frame","surface","surface_gain","response"]].mean()
    mean["n"] = counts.size()["size"]
    mean = mean.merge(scans[["scan_id","frames","visit","cell","phase","catalog"]],on="scan_id",validate="m:1")
    return mean[mean.n==mean.frames].sort_values(["designation","visit","scan_id"]).reset_index(drop=True)


def matrices(g, columns, inject=False):
    """Project out each visit constant before solving the common harmonic fit."""
    rows = []
    for visit,h in g.groupby("visit"):
        theta = 2*np.pi*(h.phase.values-clock.combined_W2)
        x = np.array([np.cos(theta),np.sin(theta),np.cos(2*theta),np.sin(2*theta)]).T
        x -= x.mean(axis=0)
        f = h[columns].to_numpy()
        if inject:
            u = h.response.values[:,None]
            wave = u/np.median(u)*np.cos(theta[:,None]-angles)
            f = np.column_stack([f,f+.006*f.mean()*wave])
        y = f/f.mean(axis=0)-1
        rows.append((visit,h.cell.iloc[0],x.T@x,x.T@y,len(h)))
    return tuple(np.asarray(z) for z in zip(*rows))


def fit(gram, rhs, weights):
    full = lambda a: np.einsum("kv,vij->kij",weights,a)
    lhs, b = full(gram),full(rhs)
    valid = np.linalg.matrix_rank(lhs)==4
    beta = np.full_like(b,np.nan)
    beta[valid] = np.linalg.solve(lhs[valid],b[valid])
    return beta


def target_results(g, info, scores, omissions):
    cols = ["surface","catalog","frame","raw","surface_gain"]
    visit,cell,gram,rhs,n = matrices(g,cols)
    rng = np.random.default_rng(1817)
    weights = np.zeros((5000,len(n)))
    for i in np.unique(cell):
        count = (cell==i).sum()
        weights[:,cell==i] = rng.multinomial(count,[1/count]*count,len(weights))
    all_weights = np.ones((1,len(n)))
    groups = cell[None,:]==np.arange(4)[:,None]
    combos = np.vstack((all_weights,groups,1-np.eye(len(n)),weights))
    b = fit(gram,rhs,combos)
    b = np.concatenate((b,b[:,:,:1]-b[:,:,1:2]),axis=2)
    for k,name in enumerate(cols+["difference"]):
        omit = b[5:5+len(n),0,k]
        trials = b[-len(weights):,0,k]
        valid = trials[np.isfinite(trials)]
        low,high = np.quantile(valid,[.025,.975]) if len(valid) else (np.nan,np.nan)
        for v,val in zip(visit,omit):
            omissions.append(dict(**info,method=name,omit=v,cosine=val))
        for i,label in enumerate(["all"]+labels):
            mask = combos[i].astype(bool)
            meta = dict(**info,method=name,group=label,scans=n[mask].sum(),visits=mask.sum(),
                        cosine=b[i,0,k],sine=b[i,1,k])
            if not i:
                meta.update(low=low,high=high,valid=len(valid),minimum=omit.min(),
                            maximum=omit.max(),without_2015=omit[visit==5][0] if 5 in visit else b[0,0,k])
            scores.append(meta)


def control_results(g):
    visit,cell,gram,rhs,n = matrices(g,["surface"],True)
    base = np.ones((1,len(n)))
    total = fit(gram,rhs,base)[0]
    b,s = total[:2]
    control = b[0]*np.cos(angles)+s[0]*np.sin(angles)
    injected = b[1:]*np.cos(angles)+s[1:]*np.sin(angles)
    return dict(star=g.designation.iloc[0],mag=g.w2mpro.iloc[0],visits=len(n),scans=len(g),
                matched=abs(g.w2mpro.iloc[0]-7.777)<=.5,
                eligible=len(n)>=15 and len(g)>=120 and np.isfinite(b[0]),cosine=b[0],sine=s[0],
                control=control,injected=injected)


def main():
    data = pd.read_csv(ROOT/"photometry.csv.gz")
    points, scores, omissions, controls = [], [], [], []
    for filled in [True,False]:
        for radius in [3.5,2.,5.]:
            g = prepare(data,radius,filled)
            if g.empty:
                print("No calibrated scans",radius,filled)
                continue
            info = dict(radius=radius,filled=filled)
            target = g[g.role=="target"]
            print(info,len(target),"target scans")
            if len(target):
                points.append(target.assign(**info))
                target_results(target,info,scores,omissions)
            if filled and radius==3.5:
                tests = g[g.role=="test"]
                for _,h in tests.groupby("designation"):
                    controls.append(control_results(h))
                tests.drop(columns="catalog").to_csv(ROOT/"field.csv",index=False,float_format="%.13g")
    trials = []
    cut = np.quantile([r["cosine"] for r in controls if r["eligible"]],.95) if any(
        r["eligible"] for r in controls) else np.nan
    for row in controls:
        null,added = row.pop("control"),row.pop("injected")
        row.update(cut=cut,false=sum(null>cut),recovered=sum(added>cut))
        for angle,a,b in zip(angles,null,added):
            trials.append(dict(star=row["star"],angle=angle,control=a,injected=b))
    for name,d in [("target",pd.concat(points)),("scores",scores),("omissions",omissions),
                   ("stars",controls),("trials",trials)]:
        pd.DataFrame(d).to_csv(ROOT/(name+".csv"),index=False,float_format="%.13g")
    print(pd.DataFrame(scores).query("method=='surface' and group=='all'").to_string(index=False))
    print(pd.DataFrame(controls).groupby("eligible")[["false","recovered"]].agg(["size","sum"]))


if __name__=="__main__":
    main()
