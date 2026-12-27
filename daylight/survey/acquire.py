"""Reduce S54 public two-minute files at fetch time. Cache only the small bin tables."""

import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
LIST = "https://tess.mit.edu/public/target_lists/2m/all_targets_S054_v1.csv"
AWS = "https://stpubdata.s3.amazonaws.com/tess/public/tid/s0054/"
FIELDS = ["SAP_FLUX", "PDCSAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"]


def targets():
    path = SCR / "s054.csv"
    if not path.exists():
        r = requests.get(LIST, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "7cb7cb2c72737a3100037e49a4283d360184d8ed17bf903d2a009076da7d5a76"
    )
    t = pd.read_csv(path, comment="#")
    t = t[(t.Camera == 3) & t.Tmag.between(13.5, 15.5)].sort_values("TICID")
    assert len(t) == 1770 and t.TICID.is_unique
    return t


def url(tic):
    tag = f"{tic:016d}"
    return (
        AWS
        + "/".join([tag[i : i + 4] for i in range(0, 16, 4)])
        + f"/tess2022190063128-s0054-{tag}-0227-s_lc.fits"
    )


def reduce(raw, tic):
    with fits.open(io.BytesIO(raw), memmap=False) as ff:
        p, h = ff[0].header, ff[1].header
        assert p["TICID"] == tic and p["SECTOR"] == 54 and p["CAMERA"] == 3
        assert (
            h["BJDREFI"] == 2457000
            and h["TIMESYS"] == "TDB"
            and abs(86400 * h["TIMEDEL"] - 120) < 0.1
        )
        data = ff[1].data
        t = data["TIME"]
        q = data["QUALITY"]
        f = np.stack([data[k] for k in FIELDS], axis=-1).astype(float)
        mask = (q == 0) & np.isfinite(t) & np.isfinite(f[:, :2]).all(1) & (f[:, :2] > 0).all(1)
        ix = np.floor(4 * t[mask]).astype(int)
        idx, where, counts = np.unique(ix, return_index=True, return_counts=True)
        assert np.all(np.diff(ix) >= 0)
        clean = f[mask]
        rows = []
        for i, j, n in zip(idx, where, counts):
            if n >= 90:
                rows.append([int(i), int(n), *np.median(clean[j : j + n], axis=0).tolist()])
        return {
            "n": len(t),
            "good": int(mask.sum()),
            "crowding": h["CROWDSAP"],
            "ra": p["RA_OBJ"],
            "dec": p["DEC_OBJ"],
            "ccd": p["CCD"],
            "sha256": sha256(raw).hexdigest(),
            "bins": rows,
        }


def mast(tic):
    return (
        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
        + url(tic).split("/")[-1]
    )


def fetch(tic):
    fname = SCR / f"{tic}.json"
    if fname.exists():
        return "cached"
    try:
        time.sleep(0.85)
        src = mast(tic) if "--mast" in sys.argv else url(tic)
        r = requests.get(src, timeout=(12, 50))
        r.raise_for_status()
        d = reduce(r.content, tic)
        d["url"] = src
        fname.write_text(json.dumps(d))
        return "ok"
    except (OSError, ValueError, KeyError, AssertionError) as e:
        return str(e)[:100]


def collect(t):
    stars = []
    bins = []
    for row in t.itertuples():
        tic = row.TICID
        path = SCR / f"{tic}.json"
        meta = json.loads(path.read_text()) if path.exists() else {}
        for record in meta.pop("bins", []):
            bins.append([tic, *record])
        stars.append(
            {
                "tic": tic,
                "tmag": row.Tmag,
                "ccd": row.CCD,
                "ra_list": row.RA,
                "dec_list": row.Dec,
                "url": url(tic),
            }
            | meta
        )
    return pd.DataFrame(stars), pd.DataFrame(
        bins, columns=["tic", "quarter", "count", "sap", "pdc", "sky", "col", "row"]
    )


if __name__ == "__main__":
    SCR.mkdir(exist_ok=True)
    t = targets()
    queue = [tic for tic in t.TICID if not (SCR / f"{tic}.json").exists()]
    snapshot = "--snapshot" in sys.argv
    if snapshot:
        saved = pd.read_csv(HERE / "stars.csv.gz")
        subset = saved.dropna(subset=["sha256"]).set_index("tic")
        queue = [tic for tic in queue if tic in subset.index]
    elif "--mast" in sys.argv:
        queue = queue[:300]
    print("Missing", len(queue), flush=True)
    with ThreadPoolExecutor(5) as pool:
        for i in range(0, len(queue), 5):
            batch = queue[i : i + 5]
            results = list(pool.map(fetch, batch))
            for tic, status in zip(batch, results):
                if status != "ok":
                    print(tic, status, flush=True)
            if i % 50 == 0:
                print(time.strftime("%T"), i + len(batch), flush=True)
            if any("503" in msg or "429" in msg for msg in results):
                print("Pausing acquisition after a service error", flush=True)
                break
    if snapshot:
        retrieved, reduced = collect(t)
        got = retrieved[retrieved.tic.isin(subset.index)].set_index("tic")
        assert got.sha256.equals(subset.sha256), (
            "Incomplete or different product, retry after service recovery"
        )
        pd.testing.assert_frame_equal(
            reduced[reduced.tic.isin(subset.index)].reset_index(drop=True),
            pd.read_csv(HERE / "bins.csv.gz"),
            check_exact=False,
            atol=1e-10,
            rtol=1e-10,
        )
        print(f"Matched {len(got)} SHA-256 values and the stored bin tables.")
        sys.exit(0)
    for d, name in zip(collect(t), ["stars", "bins"]):
        d.to_csv(HERE / f"{name}.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
        print(name, d.shape)
