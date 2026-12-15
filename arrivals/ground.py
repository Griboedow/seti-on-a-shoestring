"""Ground reserve. Run only on the frozen list produced by tess.py."""
from io import BytesIO
import time

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time

from geometry import CACHE, PALOMAR, ROOT


URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
FOLDER = CACHE / "ztf"
SCALE = np.log(10.) / 2.5


def mjd(row):
    return row.obsjd - 2400000.5 + 15/86400


def query(row, radius):
    """Increase cone size only as needed for the eight closest controls."""
    FOLDER.mkdir(parents=True, exist_ok=True)
    path = FOLDER / f"{row.name}-{radius}.csv"
    if not path.exists():
        params = dict(CIRCLE=f"{row.RA:.8f} {row.Dec:.8f} {radius/3600:.10f}",
                      TIME=f"{mjd(row)-365.001:.7f} {mjd(row)+365.001:.7f}",
                      BANDNAME=row.filtercode[1], NOBS_MIN=21, FORMAT="csv")
        for attempt in range(3):
            time.sleep(2 + 8 * attempt)
            try:
                r = requests.get(URL, params=params, timeout=(15, 150))
                r.raise_for_status()
                if b"mjd" not in r.content[:1500].lower():
                    raise ValueError(f"Unexpected light curve response for node {row.name}")
                path.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError) as err:
                status = getattr(getattr(err, "response", None), "status_code", None)
                if attempt == 2 or status in (403, 429):
                    raise
    data = pd.read_csv(BytesIO(path.read_bytes()), comment="#", low_memory=False)
    data.columns = data.columns.str.lower()
    # IRSA CSV writes detector identifiers in hexadecimal. Its MJD in these
    # files is the shutter opening. Check HJD independently before converting.
    for key in ("ccdid", "qid"):
        data[key] = data[key].map(lambda v: int(str(v), 0))
    sample = data[data.expid == row.expid]
    if not sample.empty:
        when = Time(mjd(row), format="mjd", scale="utc", location=PALOMAR)
        p = SkyCoord(sample.ra.to_numpy(), sample.dec.to_numpy(), unit="deg")
        helio = when.light_travel_time(p, kind="heliocentric").to_value("day")
        dh = (sample.hjd.to_numpy() - when.jd - helio) * 86400
        if np.max(np.abs(dh)) >= 1:
            raise ValueError(f"HJD inconsistent with the frozen exposure for node {row.name}")
        if (np.abs(sample.mjd - (row.obsjd - 2400000.5)) * 86400 < 1).all():
            data["mjd"] += data.exptime / (2 * 86400)
        if not (np.abs(data.loc[sample.index, "mjd"] - mjd(row)) * 86400 < 1).all():
            raise ValueError(f"MJD inconsistent with the frozen exposure for node {row.name}")
    return data


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def individual(q, target, center):
    """One exposure compared with its own object's other same-band visits."""
    baseline = q[np.abs(q.mjd - center).between(1, 365, inclusive="right")].copy()
    baseline = baseline.drop_duplicates("mjd")
    if len(baseline) < 20:
        return None
    ref = np.median(baseline.mag)
    past = np.expm1(-SCALE * (baseline.mag.to_numpy() - ref))
    x = np.expm1(-SCALE * (target.mag - ref))
    scatter = mad(past)
    quoted = SCALE * (1+x) * target.magerr
    err = np.hypot(max(quoted, scatter), 1.2533 * scatter / np.sqrt(len(baseline)))
    return dict(oid=int(target.oid), separation=target.sep, n=len(baseline), mag=target.mag,
                ref_mag=ref, excess=x, quoted=quoted, scatter=scatter, err=err)


def measure(data, row):
    center = mjd(row)
    dat = data[(data.field == row.field) & (data.ccdid == row.ccdid) & (data.qid == row.qid)
               & (data.filtercode == row.filtercode) & (data.catflags == 0)
               & (data.magerr > 0) & np.isfinite(data.magerr) & np.isfinite(data.mag)]
    event = dat[(dat.expid == row.expid) & (np.abs(dat.mjd - center) * 86400 < 1)].copy()
    if event.empty:
        return dict(status="no valid detection in cone"), []
    dra = ((event.ra - row.RA + 180) % 360 - 180) * np.cos(np.radians(row.Dec))
    event["sep"] = np.hypot(dra, event.dec - row.Dec) * 3600
    event = event.sort_values(["sep", "oid"]).drop_duplicates("oid")
    if event.iloc[0].sep > 1.5:
        return dict(status="no match"), []
    if (event.sep < 3).sum() != 1:
        return dict(status="ambiguous match"), []
    target = event.iloc[0]
    primary = individual(dat[dat.oid == target.oid], target, center)
    if primary is None:
        return dict(status="short baseline"), []
    controls = []
    for r in event[event.sep.between(6., 180.)].itertuples():
        v = individual(dat[dat.oid == r.oid], r, center)
        if v is not None and max(v["quoted"], v["scatter"]) <= .03:
            controls.append(v)
        if len(controls) == 8:
            break
    return combine(primary, controls)


def combine(primary, controls):
    primary["nc"] = len(controls)
    if len(controls) < 3:
        return dict(**primary, status="few controls"), controls
    x = np.array([a["excess"] for a in controls])
    comp = np.median(x)
    ref_err = 1.2533 * max(mad(x), np.median([a["err"] for a in controls])) / np.sqrt(len(x))
    corrected = primary["excess"] - comp
    sigma = np.hypot(primary["err"], ref_err)
    return dict(**primary, status="covered", control=comp, control_err=ref_err,
                corrected=corrected, sigma=sigma, z=corrected / sigma), controls


def check(row):
    for radius in (45, 90, 180):
        result, controls = measure(query(row, radius), row)
        if len(controls) >= 8 or result["status"] not in {"covered", "few controls"}:
            break
    return dict(**result, radius=radius), controls


def main(evaluate=check):
    selection = pd.read_csv(ROOT / "nominations.csv")
    nodes = pd.read_csv(ROOT / "positions.csv").set_index("node")
    rows, comparisons = [], []
    for p in selection.itertuples():
        row = nodes.loc[p.node]
        assert row.TICID == p.TICID and row.expid == p.expid
        result, controls = evaluate(row)
        rows.append(dict(pair=p.pair, node=p.node, **result))
        comparisons.extend(dict(node=p.node, **r) for r in controls)
        print(p.rank, p.node, result["status"], len(controls), flush=True)
    g = pd.DataFrame(rows)
    if "oid" in g:
        g["oid"] = g.oid.astype("Int64")
    g.to_csv(ROOT / "ground.csv", index=False, float_format="%.8g", lineterminator="\n")
    pd.DataFrame(comparisons).to_csv(ROOT / "controls.csv", index=False,
                                     float_format="%.8g", lineterminator="\n")
    covered = g.status == "covered"
    print("Both covered:", covered.groupby(g.pair).all().sum())
    if not covered.any():
        return
    for amp in (0., .05, .1):
        x = g.corrected + amp
        good = covered & (x >= .03) & (x >= 4 * g.sigma)
        print(f"Added {amp:g}, passing measurements and pairs:", good.sum(), good.groupby(g.pair).all().sum())


if __name__ == "__main__":
    main()
