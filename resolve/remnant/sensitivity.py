"""Refit the original spectroscopic clock draws and test sign recovery on actual masks."""
import sys
import pandas as pd
import numpy as np
from model import (ROOT, PROJECT, CLOCK, design, samples, save, pooled_data,
                   visit_fit, LABELS)

sys.dont_write_bytecode = True
sys.path.insert(0,str(PROJECT / "five/remnant"))
from calibrate import estimate


def clocks(d, info, draws):
    estimates = [[] for _ in LABELS]
    field = "all" if info["field"] else "raw"
    for visit, g in d.assign(raw=1.).groupby("visit"):
        fit = visit_fit(g)
        if fit["eligible"]:
            v = estimate(g, draws, field)
            assert abs(v[0]-fit["cosine"]) < 1e-10
            estimates[int(g.cell.iloc[0])].append(v[1:])
    for name, group in zip(LABELS+["minimum"],estimates+[None]):
        if group is None:
            if min(map(len, estimates))<3:
                continue
            x = np.min([np.mean(e,axis=0) for e in estimates],axis=0)
        else:
            if len(group)<3:
                continue
            x = np.mean(group,axis=0)
        x = x[np.isfinite(x)]
        yield dict(**info,group=name,valid=len(x),positive=np.sum(x>0),
                   q025=np.quantile(x,.025),q975=np.quantile(x,.975))


def leakage(d, info):
    # Re-normalize and reweight each visit after a pure twice-orbital addition.
    # This introduces a small nonlinear term even though the linear design
    # separates the orbital and twice-orbital cosines exactly.
    mean = (d.flux*d.wt).groupby(d.visit).transform("sum")/d.wt.groupby(d.visit).transform("sum")
    trial = d.assign(flux=d.flux+.01*mean*design(d)[:,3])
    for k,label in enumerate(LABELS+["all"]):
        pair = []
        for source in [d,trial]:
            block = source[source.cell==k] if k<4 else source
            _,_,_,a,b,_ = pooled_data(block)
            pair.append(np.linalg.solve(a.sum(axis=0),b.sum(axis=0))[0])
        yield dict(**info,group=label,before=pair[0],after=pair[1],delta=pair[1]-pair[0])


def inject(d, info):
    units, cells, _, gx, rhs, xbar = pooled_data(d)
    rng = np.random.default_rng(63976)
    # The same sign for a visit on every processing branch.
    signs = rng.choice([-1.,1.],size=(4096,21))[:,units-2]
    single = []
    for i, unit in enumerate(units):
        g = d[d.visit==unit]
        fit = visit_fit(g)
        if not fit["eligible"]:
            continue
        mu = fit["weighted_mean"]
        x = design(g)
        y = g.flux.values
        w = np.sqrt(g.wt.values)
        M = np.linalg.pinv(x*w[:,None])*w
        assert np.max(abs(M @ x - np.eye(5))) < 1e-10
        # A pure second cosine cannot induce a first cosine on this design.
        assert abs((M @ (y+.01*mu*x[:,3]))[1]/fit["mean"]-fit["cosine"])<1e-10
        single.append((i,fit))
    for amp in [0.,.006,.01,.02]:
        visits, pooled = [],[]
        for k in range(4):
            group = []
            for i,fit in single:
                if cells[i] != k:
                    continue
                mu = fit["weighted_mean"]
                mean = mu + signs[:,i]*(fit["mean"]-mu)
                b = signs[:,i]*fit["mean"]*fit["cosine"] + amp*mu
                group.append(b/mean)
            if len(group)>=3:
                visits.append(np.mean(group,axis=0))
            parts = cells==k
            # Recompute the visit means and their effect on weights after each
            # injection. The mean is invariant to reflecting its deviations.
            ratio = 1+amp*xbar[parts]
            gram = np.sum(gx[parts]*ratio[:,None,None]**2,axis=0)
            h = signs[:,parts] @ (ratio[:,None]*rhs[parts])
            h += amp*np.sum(ratio[:,None]*gx[parts,:,0],axis=0)
            pooled.append(np.linalg.solve(gram,h.T)[0])
            assert abs(np.linalg.solve(gram,.01*gram[:,2])[0])<1e-10
        for model, result in [("visits",visits),("pooled",pooled)]:
            if len(result) == 4:
                minima = np.min(result,axis=0)
                yield dict(**info,model=model,added=amp,draws=len(minima),
                           positive=sum(minima>0),median=np.median(minima))


if __name__ == "__main__":
    rv = pd.read_csv(PROJECT / "epoch/rv.csv.gz").query("converged and enough_scans")
    draws = pd.concat([CLOCK.to_frame().T, rv], ignore_index=True)
    draws = draws[["period","epoch","combined_W2"]].astype(float)
    assert len(draws) == 3997
    calibration, power, residual = [], [], []
    for info,d in samples():
        kept = d[~d.reject]
        calibration.extend(clocks(kept,info,draws))
        power.extend(inject(kept,info))
        residual.extend(leakage(kept,info))
    save(calibration,"clocks")
    save(power,"injections")
    save(residual,"leakage")
    print(pd.DataFrame(calibration).query("group=='minimum'").to_string(index=False))
    print(pd.DataFrame(power).query("cut=='r15'").to_string(index=False))
