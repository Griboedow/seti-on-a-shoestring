"""Whole-group robustness, retaining paired scans in every draw."""
import argparse
import numpy as np
from fit import SEED, DA, data, solve, field_clean, clock_change, summarize, M1, P, T, A_SIN, inputs

FIELDS = ["mass","incl_deg","beta","parallax_mas","semimajor_mas","theta_deg"]


def interval(name, records):
    result = []
    for key in FIELDS:
        values = np.array([d[key] for d in records])
        quantiles = np.quantile(values,[.025,.16,.5,.84,.975])
        result.append(dict(test=name, parameter=key, n=len(values),
                           **dict(zip(["q025","q16","median","q84","q975"],quantiles))))
    return result


def run(count):
    inputs()
    da = DA()
    a,b,i,j,x,y,xa,ya,xb,yb = data()
    g = a["groups"]
    n = g.max()+1
    best, res, coef = solve(x,y,da)
    paired, rdiff, co = solve(xa,ya-field_clean(xb,yb),da)
    assert best["sense"] == paired["sense"]
    sense = best["sense"]
    time = np.mean(a["t"],axis=1)
    rng = np.random.default_rng(SEED)
    draws = {s:[] for s in ("group_weights","group_weights_and_RV","paired_weights_and_RV","wild_signs_and_RV")}
    for k in range(count):
        # Exponential weights normalized by their sum would be Dirichlet(1,...,1).
        w = rng.exponential(size=n)[g]
        signs = rng.choice([-1,1],size=n)[g]
        p = rng.normal(P, .00000048)
        epoch = rng.normal(T, .00029)
        kw = dict(primary=rng.normal(M1,.01),rv=rng.normal(1.,.0000089/A_SIN),sense=sense)
        xp = clock_change(x,p,epoch,time)
        xap = clock_change(xa,p,epoch,time[i])
        yc = ya - field_clean(xb,yb,w[i])
        draws["group_weights"].append(solve(x,y,da,weight=w,sense=sense)[0])
        draws["group_weights_and_RV"].append(solve(xp,y,da,weight=w,**kw)[0])
        draws["paired_weights_and_RV"].append(solve(xap,yc,da,weight=w[i],**kw)[0])
        draws["wild_signs_and_RV"].append(solve(xp,y+(signs-1)*res,da,**kw)[0])
    jack = []
    for kind in range(n):
        w = (g != kind).astype(float)
        base = solve(x,y,da,weight=w,sense=sense)[0]
        wc = w[i]
        diff = solve(xa,ya-field_clean(xb,yb,wc),da,weight=wc,sense=sense)[0]
        jack.append(dict(omitted_group=kind,visits_removed=np.sum(g==kind),paired_removed=np.sum(g[i]==kind),
                         mass=base["mass"],paired_mass=diff["mass"], incl_deg=base["incl_deg"]))
    summarize("delete_group.csv",jack)
    intervals = []
    for kind, records in draws.items():
        assert all(.401 < r["mass"] < 1.179 for r in records)
        intervals.extend(interval(kind,records))
        print(kind, np.around(np.quantile([r["mass"] for r in records],[.025,.16,.5,.84,.975]),5))
    summarize("uncertainty.csv",intervals)
    print("jackknife",np.min([r["mass"] for r in jack]),np.max([r["mass"] for r in jack]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--draws",type=int,default=4096)
    run(p.parse_args().draws)
