"""Public NEOWISE single-exposure fields for fixed, ranked sky positions."""

import gzip
import io
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

from common import DTYPE, SCR, log, read, sha

GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
FIELDS = [
    "ra",
    "dec",
    "mjd",
    "scan_id",
    "frame_num",
    "w1mpro",
    "w1sigmpro",
    "w2mpro",
    "w2sigmpro",
    "w1rchi2",
    "w2rchi2",
    "w1sat",
    "w2sat",
    "cc_flags",
    "moon_masked",
    "qual_frame",
    "sso_flg",
    "nb",
]
LOCK = threading.Lock()
LIMIT = [0.0]
CACHE = SCR / "neowise"
CACHE.mkdir(exist_ok=True)


def query(s):
    # Cone center is near the middle of the NEOWISE-R time range, J2019.
    a = s.ra + 3 * s.pmra / (3.6e6 * np.cos(np.radians(s.dec)))
    b = s.dec + 3 * s.pmdec / 3.6e6
    r = 1.6 + 0.0058 * np.hypot(s.pmra, s.pmdec) + 0.001 * max(0, s.parallax)
    return {
        "catalog": "neowiser_p1bs_psd",
        "objstr": f"{a:.9f} {b:+.9f}",
        "spatial": "cone",
        "radius": f"{r:.4f}",
        "radunits": "arcsec",
        "outfmt": 1,
        "selcols": ",".join(FIELDS),
    }


def decode(data):
    lines = data.splitlines()
    meta = next((x for x in lines if x.startswith(b"\\RowsRetrieved")), None)
    if not meta:
        raise RuntimeError("archive: " + str(data[:110]))
    expected = int(meta.split(b"=")[1])
    if not expected:
        return pd.DataFrame(columns=FIELDS)
    header = next(j for j, x in enumerate(lines) if x.startswith(b"|"))
    cols = lines[header].decode().replace("|", " ").split()
    q = pd.read_csv(
        io.BytesIO(data),
        sep=r"\s+",
        skiprows=header + 4,
        names=cols,
        usecols=FIELDS,
        na_values=["null"],
        dtype=DTYPE,
    )
    if len(q) != expected:
        raise RuntimeError("truncation")
    return q[FIELDS]


def cache(s):
    return CACHE / f"{int(s.tic)}.csv.gz"


def fetch(s, deadline=None):
    path = cache(s)
    if path.exists():
        return True
    if deadline and time.time() >= deadline:
        return None
    t = time.monotonic()
    for attempt in range(2):
        try:
            with LOCK:
                time.sleep(max(0, LIMIT[0] - time.monotonic()))
                LIMIT[0] = time.monotonic() + 1.6
            if deadline and time.time() >= deadline:
                return None
            r = requests.get(GATOR, params=query(s), timeout=(20, 125))
            if r.status_code in (429, 503):
                with LOCK:
                    LIMIT[0] = max(LIMIT[0], time.monotonic() + 100)
            r.raise_for_status()
            q = decode(r.content)
            buf = q.to_csv(index=False, lineterminator="\n", float_format="%.13g").encode()
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(gzip.compress(buf, compresslevel=3, mtime=0))
            tmp.replace(path)
            log(s.rank, s.tic, len(q), round(time.monotonic() - t, 1), sha(buf)[:12])
            return True
        except (requests.RequestException, ValueError, RuntimeError) as e:
            log("failed", s.rank, s.tic, attempt, str(e)[:165])
            if not attempt:
                time.sleep(15)
    return False


def download(lo=None, hi=None, workers=1, deadline=None):
    stars = read("stars.csv.gz")
    if lo is None:
        planned = read("inventory.csv").tic
        records = stars[stars.tic.isin(planned)]
    else:
        records = stars[stars["rank"].between(lo, hi)]

    def take(s):
        if deadline and time.time() >= deadline:
            return None
        return fetch(s, deadline)

    with ThreadPoolExecutor(min(workers, 2)) as pool:
        result = list(pool.map(take, records.itertuples()))
    log("completion", len(result), result.count(True), result.count(False), result.count(None))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        download()
    else:
        download(
            int(sys.argv[1]),
            int(sys.argv[2]),
            int(sys.argv[3]),
            float(sys.argv[4]) if len(sys.argv) > 4 else None,
        )
