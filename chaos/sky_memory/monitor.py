"""Capture the historical RXTE/ASM and Swift/BAT GX 339−4 records."""
import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
ASM_URL = "https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/definitive_1dwell/colors/xa_gx339-4_d1.col"
ASM_SHA = "960735ac7985bcf7a5faf262bb15dc3c8dbe83e2837001c11d3b077be32c2b5d"
BAT_URL = "https://swift.gsfc.nasa.gov/results/transients/weak/GX339-4.lc.txt"
START = 50100
BINS = 1870


def pin(name, payload):
    path = HERE / name
    if not path.exists():
        path.write_bytes((json.dumps(payload, indent=2, sort_keys=True) + "\n").encode())
    if json.loads(path.read_text()) != payload:
        raise ValueError(f"{name} mismatch")


def hash_file(name):
    return hashlib.sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def lock(name, files):
    pin(name, {k: hash_file(k) for k in files})


def save(name, table):
    dest = HERE / name
    if not dest.exists():
        table.to_csv(dest, index=False, float_format="%.12g", lineterminator="\n")
    pd.testing.assert_frame_equal(table.reset_index(drop=True), pd.read_csv(dest),
                                  check_dtype=False, check_exact=False, atol=1e-10, rtol=1e-10)


def acquire(url, fetch):
    path = SCR / url.split("/")[-1]
    if url == ASM_URL and not path.exists():
        prior = HERE.parent / "accretion" / "scratch" / path.name
        if prior.exists():
            return prior.read_bytes()
    if not path.exists() and fetch:
        r = requests.get(url, timeout=(15, 120))
        r.raise_for_status()
        if url == ASM_URL and hashlib.sha256(r.content).hexdigest() != ASM_SHA:
            raise ValueError("Unexpected ASM file")
        if url == BAT_URL and not r.content.startswith(b"# Swift-BAT daily average light curve for GX 339-4"):
            raise ValueError("Unexpected BAT header")
        SCR.mkdir(exist_ok=True)
        path.write_bytes(r.content)
    return path.read_bytes()


def asm(data, result):
    if hashlib.sha256(data).hexdigest() != ASM_SHA:
        raise ValueError("ASM digest changed")
    with fits.open(io.BytesIO(data)) as hd:
        h, x = hd[1].header, hd[1].data
        assert h["TIMEUNIT"] == "d" and h["TIMEZERO"] == 0 and h["INSTRUME"] == "ASM"
        day = np.floor(x["TIME"] + h["MJDREFI"] + h["MJDREFF"]).astype(int)
        good = (np.isfinite(x["RATE"]) & np.isfinite(x["ERROR"]) & (x["ERROR"] > 0) &
                (x["TIMEDEL"] >= 30) & (x["RDCHI_SQ"] >= 0) & (x["RDCHI_SQ"] <= 2))
        band = np.char.strip(x["BAND"])
        for k in "BC":
            use = good & (band == k)
            df = pd.DataFrame(dict(bin=(day[use]-START)//3, day=day[use],
                                   rate=x["RATE"][use].astype(float), sq=x["ERROR"][use].astype(float)**2))
            group = df.groupby("bin")
            count = group.size()
            enough = (count >= 6) & (group.day.nunique() >= 2)
            result[k] = group.rate.median().where(enough)
            result[k+"_err"] = (1.253 * np.sqrt(group.sq.sum()) / count).where(enough)
            result[k+"_n"] = count.reindex(result.index, fill_value=0)
        return len(x)


def bat(data, result):
    # The monitoring file appends new days. Pin numeric history only.
    raw = np.loadtxt(io.BytesIO(data), usecols=(0, 1, 2, 7, 8))
    raw = raw[(raw[:, 0] >= 53700) & (raw[:, 0] < START + BINS*3)]
    assert np.all(np.diff(raw[:, 0]) > 0) and len(raw) > 500
    day, rate, err, flag, exposure = raw.T
    valid = np.isfinite(raw).all(axis=1) & (err > 0) & (flag == 0) & (exposure > 0)
    idx = ((day[valid]-START)//3).astype(int)
    weight = err[valid]**-2
    total = np.bincount(idx, weights=weight, minlength=BINS)
    wrate = np.bincount(idx, weights=weight*rate[valid], minlength=BINS)
    total[total == 0] = np.nan
    result["BAT"] = wrate / total
    result["BAT_err"] = total**-.5
    result["BAT_n"] = np.bincount(idx, minlength=BINS)
    return dict(rows=len(raw), valid=int(valid.sum()), first=int(raw[0, 0]), last=int(raw[-1, 0]),
                sha256=hashlib.sha256(raw.astype("<f8").tobytes()).hexdigest())


def reduce(fetch):
    result = pd.DataFrame(dict(mjd=START + 1.5 + 3*np.arange(BINS)))
    n = asm(acquire(ASM_URL, fetch), result)
    history = bat(acquire(BAT_URL, fetch), result)
    pin("sources.json", dict(asm_url=ASM_URL, asm_sha256=ASM_SHA, asm_rows=n,
                             bat_url=BAT_URL, bat_history=history))
    save("bins.csv", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    lock("acquisition.json", ["protocol.md", "monitor.py"])
    reduce(args.fetch)
