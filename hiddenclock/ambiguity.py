"""Find vertex witnesses, then explicitly put each prediction back into its observed exposure."""
import time

import numpy as np
import pandas as pd

from clock_search import HERE, SCRATCH, DT
from correct import scheduled


CASES = [("steady", 365.25, 0.), ("one_year", 365.25, 499.), ("two_years", 730.5, 792.)]


def forward(t, cycles, period, intercept, phase, orbit, days):
    emitted = intercept+cycles*period
    predicted = emitted+days*np.sin(2*np.pi*emitted/orbit+phase)
    worst = np.max(abs(t-predicted))
    assert worst <= DT/2+1.e-9, (worst, period, intercept)
    return 86400*(DT/2-worst)


def bounds(t, cycles, orbit, days):
    # Sufficient inner intervals in days. t and intercept use BKJD minus 100.
    assert np.all(np.diff(cycles) > 0)
    angles = 2*np.pi*np.arange(128)/128 if days else np.array([0.])
    margin = (DT/2+days)*days*2*np.pi/orbit
    half = DT/2-margin
    assert half > 0
    values = t[None, :]-days*np.sin(angles[:, None]+2*np.pi*t[None, :]/orbit)
    j, i = np.tril_indices(len(t), -1)
    dc = cycles[j]-cycles[i]
    lo = np.full(len(angles), .75)
    hi = np.full(len(angles), 12.)
    # Block large pair lists to avoid allocating a cube for the fastest clocks.
    for start in range(0, len(dc), 1536):
        sl = slice(start, start+1536)
        gap = values[:, j[sl]]-values[:, i[sl]]
        lo = np.maximum(lo, ((gap-2*half)/dc[sl]).max(axis=1))
        hi = np.minimum(hi, ((gap+2*half)/dc[sl]).min(axis=1))
    valid = lo <= hi
    out = dict(phases=valid.sum(), ambiguous=False)
    if not valid.any():
        return out
    for name, periods, k in [("low", lo, np.where(valid, lo, np.inf).argmin()),
                             ("high", hi, np.where(valid, hi, -np.inf).argmax())]:
        p, a = periods[k], angles[k]
        v = values[k]-cycles*p
        epoch = (v.max()+v.min())/2
        slack = forward(t, cycles, p, epoch, a, orbit, days)
        out.update({name: p, name+"_phase": a, name+"_epoch": epoch,
                    name+"_slack_s": slack})
    tol = DT/800
    out["width"] = (out["high"]/out["low"]-1)/tol
    out["ambiguous"] = out["low"]*(1+tol) < out["high"]*(1-tol)
    return out


def trials(k):
    early, late = [np.load(SCRATCH/f"{k}_{stage}.npy") for stage in ["early", "late"]]
    for arr in [early, late]:
        arr[:, -1] = 0.  # Supply the identities of accepted injections.
    for seed in range(3000, 3032):
        rng = np.random.default_rng([260926, k, seed])
        p = np.exp(rng.uniform(np.log(.75), np.log(12.)))
        offset, phase = rng.uniform(0., p), rng.uniform(0, 2*np.pi)
        for tag, orbit, seconds in CASES:
            hits = []
            for j, data in enumerate([early, late]):
                events, _, _, n = scheduled(data, p, offset, .3, 0., [83, k, seed, j],
                                             (orbit, seconds, phase))
                assert n == len(events)
                hits.append(events)
            use = len(hits[0]) >= 6 and len(np.unique(hits[0][:, 2])) >= 2
            for window, data in [("early", hits[0]), ("both", np.vstack(hits))]:
                meta = dict(kepid=k, seed=seed, case=tag, period=p, offset=offset,
                            phase=phase, window=window, hits=len(data), eligible=use)
                if use:
                    t = data[:, 0]-100
                    count = np.rint((t-offset)/p).astype(int)
                    forward(t, count, p, offset, phase, orbit, seconds/86400)
                    meta.update(bounds(t, count, orbit, seconds/86400))
                yield meta


def summary(df):
    g = df[df.eligible].copy()
    g["missing"] = g.phases.eq(0)
    g["ambiguous"] = g.ambiguous.astype(int)
    return g.groupby(["case", "window"]).agg(
        eligible=("seed", "size"), missing=("missing", "sum"),
        ambiguous=("ambiguous", "sum"), median_width=("width", "median"))


if __name__ == "__main__":
    start = time.monotonic()
    keys = sorted(pd.read_csv(HERE/"soft_trials.csv.gz").kepid.unique())
    rows = []
    for i, k in enumerate(keys):
        rows.extend(trials(int(k)))
        print(i+1, k, round(time.monotonic()-start, 1), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(HERE/"ambiguity_trials.csv.gz", index=False, float_format="%.16g",
                 compression={"method": "gzip", "mtime": 0})
    totals = summary(table)
    totals.to_csv(HERE/"ambiguity.csv", float_format="%.10g")
    print(totals)
