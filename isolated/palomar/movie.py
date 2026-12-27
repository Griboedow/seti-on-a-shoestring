"""One TESScut product at a time. Full-resolution movies are not retained."""

import hashlib
import io
import json
import sys
import time
import zipfile
from functools import lru_cache

import numpy as np
import pandas as pd
import requests
from astropy.constants import c
from astropy.io import fits
from astropy.wcs import WCS
from inventory import ROOT, SCR, xyz
from scipy.interpolate import CubicHermiteSpline

from aperture import assess

MAST = "https://mast.stsci.edu/tesscut/api/v0.1/"
PREDICTIONS = "c0208d22194026e83a18b57a16a4c0bd5481b77ef2ab9c6bf64678f976bb1d61"
SIZE = 21
HALF = SIZE // 2
LIGHT_DAYS = 1 / c.to_value("au/d")
ORB_DIGEST = "2b482cacc675a6c279d88580ea4bb33114e4fb4e4a28515acb6c3dc88e9f1fcb"


@lru_cache(maxsize=1)
def trajectory():
    # The existing repository ephemeris is in the ICRF, origin SSB, TDB.
    file = ROOT.parents[1] / "footprints" / "trajectory.npz"
    assert hashlib.sha256(file.read_bytes()).hexdigest() == ORB_DIGEST
    with np.load(file) as h:
        a = h["state"]
    return CubicHermiteSpline(a[:, 0], a[:, 1:4], a[:, 4:7], axis=0, extrapolate=False)


def clock(btjd, corr, nom):
    obs = btjd - corr
    direction = xyz(nom.ra, nom.dec)[0]
    delay = trajectory()(obs) @ direction * LIGHT_DAYS
    change = (delay - corr) * 86400
    assert np.isfinite(delay).all() and np.nanmax(abs(change)) < 100
    return obs + delay, change


def params(nom):
    return {"ra": f"{nom.ra:.9f}", "dec": f"{nom.dec:.9f}"}


def sectors(session, nom):
    p = SCR / f"m{nom.rank}_sectors.json"
    if not p.exists():
        r = session.get(MAST + "sector", params=params(nom), timeout=(20, 60))
        r.raise_for_status()
        assert "results" in r.json()
        p.write_text(r.text)
    return [s for s in json.loads(p.read_text())["results"] if int(s["sector"]) == nom.sector]


def cutout(session, nom):
    params_full = dict(**params(nom), y=SIZE, x=SIZE, units="px", sector=nom.sector)
    t0 = time.monotonic()
    with session.get(MAST + "astrocut", params=params_full, timeout=(30, 240)) as reply:
        reply.raise_for_status()
        raw = reply.content
        url = requests.Request("GET", MAST + "astrocut", params=params_full).prepare().url
    print("TESScut", nom.rank, len(raw), "bytes", round(time.monotonic() - t0, 1), "s", flush=True)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names = sorted(n for n in z.namelist() if n.lower().endswith(".fits"))
        assert len(names) >= 1
        assert z.getinfo(names[0]).file_size < 140_000_000
        data = z.read(names[0])
    with fits.open(io.BytesIO(data), memmap=False) as h:
        a = h[1].data
        head = h[0].header
        assert head["SECTOR"] == nom.sector
        u, v = WCS(h[2].header).all_world2pix([[nom.ra, nom.dec]], 0)[0]
        assert abs(u - HALF) <= 1.5 and abs(v - HALF) <= 1.5
        raw_time = a["TIME"].astype(float)
        corr = a["TIMECORR"].astype(float)
        valid = np.isfinite(raw_time) & np.isfinite(corr)
        time_bjd, dt = clock(raw_time[valid], corr[valid], nom)
        m = {
            "x": u,
            "y": v,
            "time": time_bjd,
            "quality": a["QUALITY"][valid].astype(int),
            "flux": a["FLUX"][valid].astype("f4"),
            "error": a["FLUX_ERR"][valid].astype("f4"),
        }
        info = {
            "rank": nom.rank,
            "source": "TESScut",
            "camera": head["CAMERA"],
            "ccd": head["CCD"],
            "sector": head["SECTOR"],
            "nfile": len(names),
            "url": url,
            "file": names[0],
            "clock_min": dt.min(),
            "clock_max": dt.max(),
            "bad_time": int((~valid).sum()),
            "science_sha256": digest(m),
        }
    return m, info


def digest(m):
    # Hash numerical inputs, independent of ZIP dates and other service metadata.
    h = hashlib.sha256()
    for k in ("x", "y", "time", "quality", "flux", "error"):
        h.update(np.asarray(m[k]).tobytes())
    return h.hexdigest()


def write_frame(path, frame):
    temp = path.with_suffix(".tmp")
    frame.to_csv(temp, index=False, float_format="%.15g")
    temp.replace(path)


def process(session, nom, family):
    index = nom.rank
    base = SCR / f"m{index}"
    registry = base.with_suffix(".source")
    if registry.exists():
        return
    available = sectors(session, nom)
    if not available:
        print("Outside TESS", index, flush=True)
        write_frame(
            registry, pd.DataFrame([{"rank": index, "source": "outside", "sector": nom.sector}])
        )
        return
    time.sleep(2.5)
    movie, source = cutout(session, nom)
    if "--inspect" in sys.argv:
        print({k: v for k, v in source.items() if not k.startswith("science")})
        print(
            movie["x"],
            movie["y"],
            movie["flux"].shape,
            movie["time"][[0, -1]],
            "median error",
            np.nanmedian(movie["error"][::300]),
        )
    assert np.isclose(np.median(np.diff(movie["time"])) * 86400, 200, atol=0.1)
    results, records, clip = assess(movie, nom, family)
    print(
        "Result",
        index,
        results["ok"],
        results["comparison_ok"],
        "score",
        round(results["score"], 2),
        results["confirmed"],
        flush=True,
    )
    write_frame(base.with_suffix(".validation"), pd.DataFrame([results]))
    write_frame(base.with_suffix(".injection"), pd.DataFrame(records))
    np.savez_compressed(base.with_suffix(".npz"), **clip)
    write_frame(registry, pd.DataFrame([source]))


def collect(table):
    registry, stats, inject, clips = [], [], [], {}
    for r in table.itertuples(index=False):
        base = SCR / f"m{r.rank}"
        source = pd.read_csv(base.with_suffix(".source"))
        registry.append(source)
        if source.source.iloc[0] == "outside":
            continue
        stats.append(pd.read_csv(base.with_suffix(".validation")))
        inject.append(pd.read_csv(base.with_suffix(".injection")))
        with np.load(base.with_suffix(".npz")) as clip:
            clips.update({f"t{r.rank}_{k}": clip[k] for k in clip.files})
    for name, pieces in [("movies", registry), ("validation", stats), ("injections", inject)]:
        result = pd.concat(pieces, ignore_index=True)
        write_frame(ROOT / f"{name}.csv", result)
    np.savez_compressed(ROOT / "clips.npz", **clips)


def main():
    path = ROOT / "nominations.csv"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PREDICTIONS
    table = pd.read_csv(path)
    chosen = [int(x) for x in sys.argv[1:] if x.isnumeric()]
    with requests.Session() as session:
        for r in table.itertuples(index=False):
            if chosen and r.rank not in chosen:
                continue
            if (SCR / f"m{r.rank}.source").exists():
                continue
            for wait in (12, 60, 150, 300):
                time.sleep(wait)
                try:
                    process(session, r, table.primary.sum())
                    break
                except requests.RequestException as exc:
                    code = getattr(getattr(exc, "response", None), "status_code", 0)
                    print("Request interrupted", r.rank, code, flush=True)
                    if wait == 300 or (code and code < 500):
                        raise
    if not chosen:
        collect(table)


if __name__ == "__main__":
    main()
