"""Descriptive TESS controls for the fixed positions. These do not change selection."""
import json

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import Bounds, LinearConstraint, milp

from tess import CACHE, ROOT, ZERO, catalog, design, fit, load_series


def check_clock(nodes):
    """Compare ground corrections with spacecraft corrections at nearby cadences."""
    utc = Time(nodes.obsjd.to_numpy() + 15/86400, format="jd", scale="utc")
    predicted = (nodes.btjd.to_numpy() + 2457000 - utc.tdb.jd) * 86400
    delta = []
    for r, path, _ in catalog():
        group = nodes[(nodes.TICID == r.TICID) & (nodes.sector == r.sector)]
        with fits.open(path, memmap=False) as hd:
            data = hd[1].data
            good = np.isfinite(data["TIME"]) & np.isfinite(data["TIMECORR"])
            times, offsets = data["TIME"][good], data["TIMECORR"][good]
            for i, t in zip(group.index, group.btjd):
                j = np.argmin(abs(times - t))
                if abs(times[j] - t) * 86400 < 65:
                    delta.append(86400 * float(offsets[j]) - predicted[i])
    print("TIMECORR minus Palomar correction, n and min/median/max seconds:",
          len(delta), np.percentile(delta, [0, 50, 100]))


def stamp(path, t):
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        seconds = (d["TIME"].astype(float) - 2800.) * 86400
        k = np.nanargmin(abs(seconds - t))
        return int(d["CADENCENO"][k]), t - seconds[k]


def excursions(lc, t):
    # Count distinct positive episodes on the same star away from the test window.
    grid = lc.time[abs(lc.time - t) > 1800]
    points = np.vstack([fit(lc, chunk)[0] for chunk in np.array_split(grid, 10)])
    p, s, z = points.T
    on = grid[(p >= .03) & (s >= .015) & (z >= 4)]
    return int(bool(len(on)) + (np.diff(on) > 600).sum()), np.isfinite(p).sum() / 720


def opportunity_time(nodes, ix):
    """Geometric upper bound for both 30 s integrations fully inside a 180 s flash."""
    times = nodes.btjd.to_numpy()[ix] * 86400
    start, stop = times.max(axis=1)-75, times.min(axis=1)+75
    total, last = 0., -np.inf
    for k in np.argsort(start):
        total += max(0., stop[k] - max(last, start[k]))
        last = max(last, stop[k])
    print("Combined time, union of times in hours:", (stop-start).sum()/3600, total/3600)
    edges = np.unique(np.sort(nodes.expid.to_numpy()[ix], axis=1), axis=0)
    incidence = (np.unique(edges)[:, None, None] == edges[None, :, :]).sum(axis=2)
    result = milp(-np.ones(len(edges)), integrality=1, bounds=Bounds(0, 1),
                  constraints=LinearConstraint(incidence, 0, 1))
    print("Maximum disjoint exposure pairs:", round(-result.fun))


def controls():
    nodes, pairs, nights, time, _ = design()
    files = list(CACHE.glob("tc_*.json"))
    if files:
        tic = pd.DataFrame([r for p in files for r in json.loads(p.read_bytes())["data"]])
        temp = tic.set_index("ID").loc[nodes.TICID.unique(), "Teff"]
        print("TIC temperatures, count and range K:", temp.count(), temp.min(), temp.max())
    check_clock(nodes)
    nominees = pd.read_csv(ROOT / "nominations.csv")
    all_files = {(r.sector, r.TICID): p for r, p, _ in catalog()}
    targets = nodes.loc[nominees.node].copy()
    targets["pair"] = nominees.pair.to_numpy()
    rows = []
    for (sec, camera, ccd), group in targets.groupby(["sector", "Camera", "CCD"]):
        cd = []
        residual = []
        for r in group.itertuples():
            index, offset = stamp(all_files[sec, r.TICID], time[r.pair])
            cd.append(index)
            residual.append(offset)
        pdc = []
        ids = []
        for other, path, _ in catalog():
            if (other.sector, other.Camera, other.CCD) != (sec, camera, ccd):
                continue
            with fits.open(path, memmap=False) as hd:
                d = hd[1].data
                k = np.searchsorted(d["CADENCENO"], cd)
                assert np.array_equal(d["CADENCENO"][k], cd)
                centers = (d["TIME"][k].astype(float) - 2800) * 86400 + np.array(residual)
            lc = load_series(path)
            values = fit(lc, centers)[0]
            pdc.append(values[:, 0])
            ids.append(other.TICID)
        for i, r in enumerate(group.itertuples()):
            local = np.array(pdc)[:, i]
            local = local[np.isfinite(local) & (np.array(ids) != r.TICID)]
            lc = load_series(all_files[sec, r.TICID])
            n, days = excursions(lc, time[r.pair])
            rows.append(dict(node=r.Index, pair=r.pair, cadence=cd[i], neighbours=len(local),
                             common=np.median(local) if len(local) else np.nan,
                             neighbours_above_3pct=np.sum(local >= .03), other_episodes=n,
                             other_live_days=days))
    result = pd.DataFrame(rows).set_index("node").loc[nominees.node]
    result.to_csv(ROOT / "audit.csv", float_format="%.8g", lineterminator="\n")
    print(result.to_string())
    print("Other episodes, stars with episodes, approximate star-days:",
          result.other_episodes.sum(), (result.other_episodes > 0).sum(), result.other_live_days.sum())
    with np.load(CACHE / "screen.npz") as f:
        keep = f["valid"]
        obs = f["obs"]
    ix = pairs.to_numpy()[keep]
    opportunity_time(nodes, ix)
    print("Retained stars, positions, exposures, nights:",
          nodes.loc[np.unique(ix), "TICID"].nunique(), len(np.unique(ix)),
          nodes.loc[np.unique(ix), "expid"].nunique(), len(np.unique(nights[keep])))
    print("Retained exposure pairs:", len(np.unique(nodes.expid.to_numpy()[ix], axis=0)))
    center = np.isfinite(obs[:, :, ZERO, :]).all(axis=(1, 2))
    print("Central-only windows:", center.sum())
    both = (obs[:, :, ZERO, 0] >= .03).all(axis=1)
    print("Both PDCSAP excesses >= 3%, central-only and retained:", both[center].sum(), both[keep].sum())


if __name__ == "__main__":
    controls()
