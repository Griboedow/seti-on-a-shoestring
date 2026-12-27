"""Frozen per-visit projection, pooled diagnostic and exact mask contributions."""
from pathlib import Path
import numpy as np
import pandas as pd
from flags import ROOT, PROJECT, LEVELS

LABELS = ["early_even","early_odd","late_even","late_odd"]
CLOCK = pd.read_csv(PROJECT / "epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").iloc[0]


def save(table, name):
    pd.DataFrame(table).to_csv(ROOT / (name+".csv"), index=False, float_format="%.11g")


def samples():
    d = pd.read_csv(ROOT / "scans.csv")
    d = d[d.verified].copy()
    for cut in ["none",*LEVELS,"r15_without_2015"]:
        full = d[d.visit != 5] if cut.endswith("2015") else d
        reject = np.zeros(len(full),bool) if cut=="none" else full[cut[:3] if cut.startswith("r15") else cut]
        for field in [False, True]:
            scale = full["all"] if field else 1.
            table = full.assign(reject=reject, flux=full.y/scale, wt=full.w*scale**2)
            yield dict(cut=cut, field=field), table


def design(d):
    t = 2*np.pi*(d.phase.values - CLOCK.combined_W2)
    return np.column_stack((np.ones(len(t)),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)))


def visit_fit(d):
    x = design(d)
    f = d.flux.values
    w = np.sqrt(d.wt.values)
    a = w[:,None]*x
    cond = np.linalg.cond(a) if len(d) >= 5 else np.inf
    ok = len(d)>=8 and cond<=10 and np.linalg.matrix_rank(a)==5
    b = np.linalg.lstsq(a,w*f,rcond=None)[0] if ok else np.full(5,np.nan)
    ok = bool(ok and b[0]>0)
    return dict(n=len(d),condition=cond,eligible=ok,mean=b[0],cosine=b[1]/b[0],
                sine=b[2]/b[0],weighted_mean=np.average(f,weights=w*w) if len(d) else np.nan)


def attribution(g):
    # This decomposition is conditional on the chosen flux origin.
    x, w, f = design(g),np.sqrt(g.wt.values),g.flux.values
    good = ~g.reject.values
    matrix = np.linalg.pinv(x*w[:,None])*w
    coef = matrix @ f
    level = np.average(f[good],weights=w[good]**2)
    contribution = matrix[1]*(f-level)/coef[0]
    kept, removed = contribution[good].sum(), contribution[~good].sum()
    assert abs(kept+removed-coef[1]/coef[0])<1e-10
    replacement = matrix @ np.where(good,f,level)
    return dict(full=coef[1]/coef[0],kept=kept,flagged=removed,
                replaced=replacement[1]/replacement[0])


def pooled_data(d):
    """Eliminate separate visit constants. Keep the four waveform columns."""
    rows = []
    for unit,g in d.groupby("visit"):
        x = design(g)[:,1:]
        w, f = g.wt.values,g.flux.values
        mean = np.average(f,weights=w)
        xbar = np.average(x,axis=0,weights=w)
        centered = x-xbar
        wt = w*mean**2
        gram = (centered.T*wt) @ centered
        rhs = (centered.T*wt) @ (f/mean-1)
        rows.append((unit,g.cell.iloc[0],len(g),gram,rhs,xbar[0]))
    return tuple(np.asarray(z) for z in zip(*rows))


def pooled(d, rng):
    unit, cell, count, gram, rhs, _ = pooled_data(d)
    # Bootstrap multiplicities preserve the four cell sizes.
    times = np.zeros((2000,len(unit)),dtype=int)
    for c in range(4):
        ids = np.where(cell==c)[0]
        times[:,ids] = rng.multinomial(len(ids),np.ones(len(ids))/len(ids),len(times))
    for k,label in enumerate(LABELS+["all"]):
        use = cell==k if k<4 else np.ones(len(cell),bool)
        a,b = gram[use],rhs[use]
        point = np.linalg.solve(a.sum(axis=0),b.sum(axis=0))
        deleted = np.linalg.solve(a.sum(axis=0)-a,(b.sum(axis=0)-b)[...,None])[:,:,0]
        m = times[:,use]
        systems = (m @ a.reshape(len(a),16)).reshape(-1,4,4)
        # A resample can select only a single sparsely covered visit.
        valid = np.linalg.matrix_rank(systems)==4
        draws = np.linalg.solve(systems[valid],(m @ b)[valid,:,None])[:,:,0]
        lo,hi = np.quantile(draws[:,0],[.025,.975])
        yield dict(group=label,scans=sum(count[use]),visits=sum(use),
                   cosine=point[0],sine=point[1],low=lo,high=hi,valid=len(draws),positive=sum(draws[:,0]>0),
                   delete_min=deleted[:,0].min(),delete_max=deleted[:,0].max())


def run():
    visits, scores, estimates, contributions = [],[],[],[]
    for key, d in samples():
        kept = d[~d.reject]
        rec = []
        for v,g in d.groupby("visit"):
            h = g[~g.reject]
            cell = int(g.cell.iloc[0])
            fit = dict(**key,visit=v,cell=cell,original=len(g),**visit_fit(h))
            visits.append(fit)
            contributions.append(dict(**key,visit=v,cell=cell,**attribution(g)))
            if fit["eligible"]:
                rec.append(fit)
        for column in ["cosine","sine","full"]:
            means = []
            row = dict(**key,term=column,retained=len(kept),fitted=sum(x["n"] for x in rec),
                       visits=len(rec))
            for cell,label in enumerate(LABELS):
                group = [r for r in rec if r["cell"]==cell]
                row[label+"_n"] = len(group)
                if column == "full":
                    values = [visit_fit(d[d.visit==r["visit"]])["cosine"] for r in group]
                else:
                    values = [r[column] for r in group]
                row[label] = np.mean(values) if values else np.nan
                means.append(row[label] if len(group)>=3 else np.nan)
            row["minimum"] = np.min(means)
            row["four_positive"] = bool(row["minimum"]>0)
            scores.append(row)
        estimates.extend(dict(**key,**item) for item in pooled(kept,np.random.default_rng(63976)))
    save(visits,"visits")
    save(scores,"scores")
    save(estimates,"pooled")
    save(contributions,"contributions")
    contrib = pd.DataFrame(contributions).groupby(["cut","field","cell"])[
        ["full","kept","flagged","replaced"]].mean().reset_index()
    save(contrib,"decomposition")
    print(pd.DataFrame(scores).query("term=='cosine'").round(5).to_string(index=False))
    print(pd.DataFrame(estimates).query("group=='all'").round(5).to_string(index=False))
    print(contrib.query("cut=='r15'").round(5).to_string(index=False))


if __name__ == "__main__":
    run()
