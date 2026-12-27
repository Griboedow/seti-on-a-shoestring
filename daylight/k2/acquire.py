"""Rehydrate the exact MAST K2 products, using the earlier local archive if available."""

import datetime as dt
import io
import json
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from time import sleep, time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated/kepler"
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
URL = "https://stpubdata.s3.amazonaws.com/k2/public/"
LOCAL = threading.local()
FIELDS = {
    "time": "TIME",
    "cad": "CADENCENO",
    "quality": "SAP_QUALITY",
    "sap": "SAP_FLUX",
    "pdc": "PDCSAP_FLUX",
    "x": "MOM_CENTR1",
    "y": "MOM_CENTR2",
}


def file(epic):
    name = f"{epic}.npz"
    cached = OLD / "scratch" / "kepler" / name
    return cached if cached.exists() else SCR / name


def catalog():
    source = pd.read_csv(OLD / "k2_files.csv.gz").query("campaign==17")
    rank = pd.read_csv(OLD / "scheduled.csv.gz").query("campaign==17").groupby("epic").size()
    source = source[["epic", "key", "sha256"]].copy()
    source["visits"] = source.epic.map(rank)
    source["cached"] = source.sha256.notna()
    return source.sort_values(["cached", "visits", "epic"], ascending=[False, False, True]).head(
        807
    )


def fetch(row):
    epic, key = row.epic, row.key
    dest = file(epic)
    if dest.exists():
        with np.load(dest) as raw:
            m = json.loads(raw["header"].item())
            return m["sha256"]
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    sleep(0.4)
    r = LOCAL.session.get(URL + key, timeout=(8, 30))
    r.raise_for_status()
    dig = sha256(r.content).hexdigest()
    with fits.open(io.BytesIO(r.content), memmap=False) as ff:
        h, d = ff[0].header, ff[1]
        assert h["KEPLERID"] == epic and h["CAMPAIGN"] == 17
        assert d.header["BJDREFI"] == 2454833 and d.header["TIMESYS"] == "TDB"
        data = {k: d.data[n] for k, n in FIELDS.items()}
        np.savez_compressed(dest, header=json.dumps({"sha256": dig}), **data)
    return dig


def one(row):
    try:
        actual = fetch(row)
        if isinstance(row.sha256, str) and row.sha256:
            assert actual == row.sha256
        return actual, ""
    except (OSError, EOFError, ValueError, KeyError) as exc:
        return "", type(exc).__name__ + " " + str(exc)[:65]


def run(initial):
    if not initial:
        cat = pd.read_csv(ROOT / "archive.csv").query('status=="ok"')
        for row in cat.itertuples():
            assert fetch(row) == row.sha256
        return
    deadline = dt.datetime(2026, 12, 27, 13, 53, tzinfo=dt.UTC).timestamp()
    if time() > deadline:
        raise RuntimeError(
            "The original acquisition window ended. Omit --initial to rebuild the fixed sample."
        )
    cat = list(catalog().itertuples())
    results = []
    errors = 0
    with ThreadPoolExecutor(2) as pool:
        for i in range(0, len(cat), 2):
            if time() > deadline or errors >= 6:
                break
            work = cat[i : i + 2]
            for row, (digest, error) in zip(work, pool.map(one, work)):
                errors = errors + 1 if error else 0
                results.append(
                    {
                        "epic": row.epic,
                        "key": row.key,
                        "sha256": digest,
                        "visits": row.visits,
                        "cached": row.cached,
                        "status": error or "ok",
                    }
                )
            if i >= 204 and (i % 20 == 4 or errors):
                print(
                    dt.datetime.now(dt.UTC).isoformat(),
                    len(results),
                    errors,
                    results[-1]["status"],
                    flush=True,
                )
                pd.DataFrame(results).to_csv(SCR / "progress.csv", index=False)
            if errors:
                sleep(8)
    pd.DataFrame(results).to_csv(ROOT / "archive.csv", index=False)
    print("done", len(results), sum(r["status"] == "ok" for r in results))


if __name__ == "__main__":
    run("--initial" in sys.argv)
