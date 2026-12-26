"""Look for rapid optical brightenings near the four radio exposure epochs."""
import hashlib

from astropy.io import fits
from astropy.time import Time
import numpy as np
import pandas as pd
import requests

from measure import scale
from orbit import bjd
from retrieve import ROOT, SCRATCH

MINUTE = 1/1440.


def get(row):
    path = SCRATCH / row["name"]
    if not path.exists():
        r = requests.get(row["url"], timeout=45)
        r.raise_for_status()
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
    data = fits.getdata(path, 1)
    t = data["TIME"].astype(float) + 2457000.
    flux = np.column_stack([data[key].astype(float) for key in ("SAP_FLUX", "PDCSAP_FLUX")])
    keep = (data["QUALITY"] == 0) & np.isfinite(t) & np.all(np.isfinite(flux) & (flux > 0), axis=1)
    t, flux = t[keep], flux[keep]
    idx = pd.to_timedelta(t-2457000, unit="day")
    base = pd.DataFrame(flux, index=idx).rolling("60min", center=True, min_periods=15).median()
    y = flux/base.to_numpy() - 1
    thresholds = np.maximum(.01, 5*np.array([scale(x) for x in y.T]))
    return t, y, thresholds


def detect(t, y, cuts):
    bright = np.all(y > cuts, axis=1)
    valid = np.diff(t) < 2.2*MINUTE
    return np.flatnonzero(bright[:-1] & bright[1:] & valid)


def starts(t, indices):
    return indices[np.r_[True, np.diff(t[indices]) > 4*MINUTE]] if len(indices) else indices


def recover(t, y, cuts, window, level):
    # Fixed detrend, missing exposures retained. Bright for two samples, then decays.
    times = np.arange(238)*2*MINUTE + window
    n = 0
    for at in times:
        use = (t >= at) & (t < at + 8*MINUTE)
        if use.sum() < 2:
            continue
        dt = (t[use] - at)/MINUTE
        add = level*np.exp(-np.maximum(0., dt-4)/5.)
        n += bool(len(detect(t[use], y[use] + add[:, None], cuts)))
    return n, len(times)


def run():
    archive = pd.read_csv(ROOT.parents[1] / "phase/archive.csv")
    obs = pd.read_csv(ROOT / "pointings.csv")
    rows = []
    for q in obs.itertuples():
        epoch = bjd([Time(q.mjd, format="mjd").isot])[0]
        sector = {762017: 19, 879018: 60, 879890: 60}.get(q.obs)
        if not sector:
            rows.append(dict(obs=q.obs, epoch_bjd=epoch, sector=None))
            continue
        row = archive[archive.name.str.contains(f"-s{sector:04d}-") &
                      archive.name.str.endswith("-s_lc.fits")].iloc[0]
        t, y, cuts = get(row)
        events = detect(t, y, cuts)
        # Compare disjoint 8 h windows anchored to the start of the sector.
        windows = np.arange(t.min(), t.max()-1/3, 1/3)
        counts = []
        for s in windows:
            if np.sum((t >= s) & (t < s+1/3)) < 200:
                continue
            idx = events[(t[events] >= s) & (t[events+1] < s+1/3)]
            counts.append(len(starts(t, idx)))
        for kind, a in (("center", epoch-1/6), ("start", epoch)):
            selected = (t >= a) & (t < a+1/3)
            ids = events[selected[events] & selected[events+1]]
            n = len(starts(t, ids))
            out = dict(obs=q.obs, sector=sector, epoch_bjd=epoch, assumption=kind,
                       samples=selected.sum(), events=n,
                       sap_cut=cuts[0], pdcsap_cut=cuts[1], control_windows=len(counts),
                       controls_with_events=sum(k > 0 for k in counts))
            if selected.any():
                out["peak"] = np.nanmax(np.min(y[selected], axis=1))
                if n:
                    out["first_bjd"] = t[ids[0]]
            for level in (.01, .02, .05):
                hits, total = recover(t, y, cuts, a, level)
                out[f"hits{int(100*level)}"] = hits
                out["trials"] = total
            rows.append(out)
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    result.to_csv(ROOT / "flares.csv", index=False, float_format="%.13g")


if __name__ == "__main__":
    run()
