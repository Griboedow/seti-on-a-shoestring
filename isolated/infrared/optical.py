"""Audit predicted TESS cadences and simulate finite integration without moving the clocks."""

import io
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from products import AWS, key

from common import ROOT, SCR, log, read, sha, write

FOLDER = SCR / "spoc"
FOLDER.mkdir(exist_ok=True)
KIND = [
    "TIME",
    "CADENCENO",
    "QUALITY",
    "SAP_FLUX",
    "SAP_FLUX_ERR",
    "PDCSAP_FLUX",
    "PDCSAP_FLUX_ERR",
    "MOM_CENTR1",
    "MOM_CENTR2",
    "SAP_BKG",
]
SHORT = ["btjd", "cadence", "quality", "sap", "esap", "pdc", "epdc", "column", "row", "background"]
OFFSETS = [0.0, -0.25, 0.25, -0.5, 0.5, -1.0, 1.0, -2.0, 2.0]
CLASSES = ["suspect", "clean", "bright", "weak"]
TRIALS = [
    ("zero", 0.0, 0.0),
    ("dip10", 10.0, 0.2),
    ("dip120", 120.0, 0.2),
    ("dip600", 600.0, 0.2),
    ("rise10", 10.0, -0.2),
    ("rise120", 120.0, -0.2),
    ("rise600", 600.0, -0.2),
]


def check():
    file = ROOT / "predictions.sha256"
    for line in file.read_text().splitlines():
        value, name = line.split()
        assert sha((ROOT / name).read_bytes()) == value, name
    return sha(file.read_bytes())


def filen(tic, sector):
    return FOLDER / f"{int(tic)}_{int(sector)}.fits"


def verify_fits(data, tic, sector):
    with fits.open(io.BytesIO(data), memmap=False) as ff:
        p, h = ff[0].header, ff[1].header
        assert p["TICID"] == tic and p["SECTOR"] == sector
        assert h["BJDREFI"] == 2457000 and h["BJDREFF"] == 0 and h["TIMESYS"] == "TDB"
        assert abs(h["TIMEDEL"] * 86400 - 120) < 0.1
        assert set(KIND) <= set(ff[1].columns.names)
        assert len(data) >= ff[1].fileinfo()["datLoc"] + ff[1].fileinfo()["datSpan"]
        assert len(data) % 2880 == 0
        d = ff[1].data
        cols = {
            k: d[n].astype(np.int64 if n in ("CADENCENO", "QUALITY") else float)
            for k, n in zip(SHORT, KIND)
        }
        meta = {
            "camera": int(p["CAMERA"]),
            "ccd": int(p["CCD"]),
            "ra": float(p["RA_OBJ"]),
            "dec": float(p["DEC_OBJ"]),
            "equinox": float(p["EQUINOX"]),
            "pmra": float(p["PMRA"]),
            "pmdec": float(p["PMDEC"]),
            "tic_version": p["TICVER"],
            "crowding": float(h["CROWDSAP"]),
            "n": len(d),
            "sha256": sha(data),
        }
    return meta, pd.DataFrame(cols)


def get(tic, sector, ver):
    path = filen(tic, sector)
    k = key(tic, sector, ver)
    stamp = AWS + k
    if not path.exists():
        for j, link in enumerate(
            [
                stamp,
                stamp,
                "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                + k.split("/")[-1],
            ]
        ):
            try:
                time.sleep([1.0, 10.0, 20.0][j])
                r = requests.get(link, timeout=(15, 95))
                if r.status_code in (403, 429, 503):
                    time.sleep(60)
                if r.status_code == 404 and j == 2:
                    return {"status": "missing", "key": k}, None
                r.raise_for_status()
                if not r.content.startswith(b"SIMPLE"):
                    raise ValueError("no FITS")
                verify_fits(r.content, tic, sector)
                path.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError, OSError) as exc:
                log(tic, sector, j, str(exc)[:155])
    if not path.exists():
        return {"status": "failed", "key": k}, None
    meta, data = verify_fits(path.read_bytes(), tic, sector)
    return dict(status="ok", key=k, **meta), data


def archive():
    log("verifying the pre-optical digest", check())
    f = read("forecast.csv")
    v = read("versions.csv").set_index("sector")
    records = []
    parts = []
    for r in f.itertuples():
        meta, q = get(r.tic, r.sector, v)
        meta.update(tic=r.tic, sector=r.sector)
        records.append(meta)
        if q is None:
            continue
        # The extraction must preserve all possible comparison or shifted windows.
        keep = np.zeros(len(q), bool)
        for delta in OFFSETS:
            keep |= abs(q.btjd - r.btjd - delta) < 0.251
        h = q[keep].copy()
        h["tic"] = r.tic
        parts.append(h)
        log("saved", r.tic, r.sector, len(h))
    # Preserve absent data as failed observations rather than successful nulls.
    meta = pd.DataFrame(
        records,
        columns=[
            "tic",
            "sector",
            "status",
            "key",
            "camera",
            "ccd",
            "ra",
            "dec",
            "equinox",
            "pmra",
            "pmdec",
            "tic_version",
            "crowding",
            "n",
            "sha256",
        ],
    )
    write(meta, "files.csv")
    frames = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=SHORT + ["tic"])
    write(frames, "cadences.csv.gz")


def good(q):
    return (
        (q.quality == 0)
        & (q.sap > 0)
        & (q.pdc > 0)
        & (q.esap > 0)
        & (q.epdc > 0)
        & np.isfinite(q[["btjd", "sap", "pdc", "esap", "epdc"]]).all(axis=1)
    ).values


def scores(q, t, crowding, sign, duration=0.0, depth=0.0):
    # Test the closest recorded midpoint. Do not shift to a better measured neighbor.
    failed = {"supported": False, "passed": False}
    if q.empty:
        return dict(status="no_cadence", **failed)
    sec = (q.btjd.to_numpy() - t) * 86400
    j = int(np.argmin(abs(sec)))
    if abs(sec[j]) > 60.0:
        return dict(status="no_cadence", **failed)
    x = q.iloc[j]
    summary = dict(
        midpoint=x.btjd,
        delta=sec[j],
        quality=int(x.quality),
        cadence=int(x.cadence),
        column=x["column"],
        row=x["row"],
        background=x.background,
        **failed,
    )
    valid = good(q)
    if not valid[j]:
        return dict(status="quality", **summary)
    if not np.isfinite(crowding) or crowding < 0.75:
        return dict(status="crowded", **summary)
    wings = valid & (abs(sec) >= 600.0) & (abs(sec) <= 21600.0)
    summary["before"] = int((wings & (sec < 0)).sum())
    summary["after"] = int((wings & (sec > 0)).sum())
    if min(summary["before"], summary["after"]) < 20:
        return dict(status="baseline", **summary)
    # The 600 s maximum template cannot touch any reference bin (600 s guard).
    overlap = max(0.0, min(sec[j] + 60.0, duration / 2) - max(sec[j] - 60.0, -duration / 2))
    factor = 1.0 - crowding * depth * overlap / 120.0
    passed, supported = True, True
    for band in ("sap", "pdc"):
        reference = q[band].to_numpy()[wings]
        med = np.median(reference)
        scatter = 1.4826 * np.median(abs(reference - med)) / med
        loss = 1.0 - x[band] * factor / med
        scale = max(0.001, scatter, x["e" + band] / med)
        summary[band + "_scatter"] = scatter
        summary[band + "_baseline"] = med
        summary[band + "_loss"] = loss
        summary[band + "_error"] = scale
        summary[band + "_sig"] = loss / scale
        if scatter > 0.02:
            supported = False
        if sign * loss < 0.05 or sign * loss < 5.0 * scale:
            passed = False
    summary["supported"] = supported
    summary["passed"] = passed and supported
    summary["status"] = "ok" if supported else "noisy"
    return summary


def controls(results):
    rows = []
    for kind, pairs in results.groupby("category"):
        for window, g in [("on", pairs[pairs.days == 0]), ("shift", pairs[pairs.days != 0])]:
            m = g[g.supported]
            rows.append(
                {
                    "category": kind,
                    "window": window,
                    "forecast": len(g),
                    "supported": len(m),
                    "unique_supported": m.tic.nunique(),
                    "passes": m.passed.sum(),
                    "stars_with_pass": m.loc[m.passed, "tic"].nunique(),
                }
            )
    return pd.DataFrame(rows)


def run():
    log("verifying the pre-optical digest", check())
    f = read("forecast.csv")
    files = read("files.csv").set_index("tic")
    frame = read("cadences.csv.gz")
    out = []
    trials = []
    for tic, kind, btjd in zip(f.tic, f["class"], f.btjd):
        g = frame[frame.tic == tic]
        m = files.loc[tic]
        ready = m.status == "ok"
        missing = {"status": m.status, "supported": False, "passed": False}
        for day in OFFSETS:
            row = (
                scores(g, btjd + day, m.crowding, -1.0 if kind == "bright" else 1.0)
                if ready
                else missing
            )
            out.append(dict(tic=tic, category=kind, days=day, **row))
        for label, duration, depth in TRIALS:
            # The same loss test for every injection, even on brightness-control timestamps.
            row = scores(g, btjd, m.crowding, 1.0, duration, depth) if ready else missing
            trials.append(
                {
                    "tic": tic,
                    "category": kind,
                    "trial": label,
                    "supported": row["supported"],
                    "passed": row["passed"],
                }
            )
    results = pd.DataFrame(out)
    tests = pd.DataFrame(trials)
    write(results, "tests.csv")
    write(tests, "templates.csv")
    write(controls(results), "controls.csv")
    aggregate = tests.groupby(["category", "trial"], as_index=False).agg(
        stars=("tic", "size"), supported=("supported", "sum"), passed=("passed", "sum")
    )
    write(aggregate, "optical_power.csv")
    print(controls(results).to_string(index=False))
    print(aggregate.to_string(index=False))
    print(results[results.days == 0].groupby(["category", "status"]).size())


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        archive()
    run()
