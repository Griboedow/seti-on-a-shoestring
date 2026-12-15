"""Retrieve experimental pairs and reduce each qualifying pulse to cycle averages."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from scipy.ndimage import uniform_filter1d

ROOT = Path(__file__).resolve().parent
SCR = ROOT/"scratch"
URL = "https://data.mendeley.com/public-api/datasets/ctnhmgbrzz/files?folder_id=6f7b88fe-488b-40fe-b07a-6401fdd82aa5&version=1"
PANEL = {"pilot": [40, 44, 52, 60], "validation": [41, 42, 43, 46, 48, 50, 54, 56, 58]}
SETTINGS = [4, 8]
PORTS = ["DIGINP", "INTLAS"]
WINDOWS = ["pre", "reference", "on", "early", "late"]


def pin(name, names, create=False):
    data = {}
    for key in names:
        b = (ROOT/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        data[key] = hashlib.sha256(b).hexdigest()
    f = ROOT/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == data


def table(name, rows, check=False):
    frame = pd.DataFrame(rows)
    f = ROOT/(name+".csv")
    if not check and not f.exists():
        frame.to_csv(f, index=False, float_format="%.14g", lineterminator="\n")
    pd.testing.assert_frame_equal(pd.read_csv(f), frame, check_dtype=False, check_exact=False,
                                  rtol=2e-7, atol=1e-8)
    return frame


def select(check=False):
    db = SCR/"files.json"
    if not check and not db.exists():
        r = requests.get(URL, timeout=(15, 75))
        r.raise_for_status()
        db.write_bytes(r.content)
    index = {x["filename"]: x["content_details"] for x in json.loads(db.read_bytes())}
    assert len(index) == 423 and index["V_time_0_0.dat"]["size"] == 0
    rows = []
    for stage, frequencies in PANEL.items():
        for f in frequencies:
            for level in SETTINGS:
                for port in PORTS:
                    name = f"{port}_{f}0_{level}.dat"
                    d = index[name]
                    rows.append(dict(file=name, stage=stage, khz=f, setting=level, channel=port,
                                     bytes=d["size"], sha256=d["sha256_hash"], url=d["download_url"]))
    return table("manifest", rows, check)


def retrieve(item):
    path = SCR/item.file
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == item.sha256:
        return
    for attempt in range(4):
        try:
            r = requests.get(item.url, timeout=(15, 120))
            r.raise_for_status()
            if len(r.content) == item.bytes and hashlib.sha256(r.content).hexdigest() == item.sha256:
                path.write_bytes(r.content)
                print(item.file, flush=True)
                return
        except requests.RequestException:
            if attempt == 3:
                raise
        time.sleep(2**attempt)
    raise RuntimeError(item.file)


def read(item):
    path = SCR/item.file
    assert path.stat().st_size == item.bytes
    assert hashlib.sha256(path.read_bytes()).hexdigest() == item.sha256
    a = pd.read_csv(path, sep="\t", header=None).to_numpy()
    assert a.shape == (500001, 3) and np.all(a[-1] == -3.278191)
    return a[:-1].T.copy()


def transitions(x):
    # Use only the digital channel to locate falling edges in the repeated programme.
    smooth = uniform_filter1d(x, 11)
    lo, hi = np.percentile(smooth, [12, 88])
    levels = np.rint(np.clip(2*(smooth-lo)/(hi-lo), 0, 2)).astype(int)
    edges = np.r_[0, np.flatnonzero(np.diff(levels))+1, len(x)]
    dt, label = np.diff(edges), levels[edges[:-1]]
    valid = ((label[:-2] == 0) & (label[1:-1] == 1) & (label[2:] == 0)
             & (dt[:-2] >= 155) & (dt[:-2] <= 180) & (dt[1:-1] >= 122)
             & (dt[1:-1] <= 145) & (dt[2:] >= 184) & (dt[2:] <= 207))
    at = np.flatnonzero(valid)+2
    raw = edges[at]
    assert len(raw) >= 300
    seq = np.rint((raw-raw[0])/1000)
    assert np.all(np.diff(seq) >= 1)
    step, intercept = np.polyfit(seq, raw, 1)
    t = step*seq+intercept
    err = np.abs(raw-t)
    assert abs(step-1000) < .1 and np.median(err) < 3
    keep = (err <= 4) & (t > 310) & (t < len(x)-210)
    return t[keep], dict(detected=len(raw), kept=int(keep.sum()), step=step,
                         jitter=np.median(err), zero_before=np.median(dt[at-2]),
                         middle=np.median(dt[at-1]), zero_after=np.median(dt[at]))


def integrate(signal, edges, khz):
    # Samples represent unit-width bins centered at integer indices.
    p = 500/khz
    k = int(np.floor(245/p+.5))
    starts = np.array([-3-k, 1-k, -8, 1, 10])
    at = edges[:, None, None]+p*(starts[:, None]+np.arange(5))+.5
    assert at.min() > 0 and at.max() < len(signal)
    s = np.r_[0., signal.cumsum()]
    j = at.astype(int)
    integral = s[j]+(at-j)*signal[j]
    averages = np.rint(1000*np.diff(integral, axis=-1)/p)
    assert np.max(abs(averages)) < 32767
    return averages.astype(np.int16)


def reduce(stage, check=False):
    if stage == "validation":
        from test import FROZEN
        pin("lock.json", FROZEN)
    if not check:
        SCR.mkdir(exist_ok=True)
    records = select(check) if stage == "pilot" else pd.read_csv(ROOT/"manifest.csv")
    chosen = records[records.stage == stage]
    if not check:
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(retrieve, chosen.itertuples()))
    data, rows = {}, []
    for (f, level), group in chosen.groupby(["khz", "setting"]):
        digital, light = [read(item) for item in group.itertuples()]
        for col, (x, y) in enumerate(zip(digital, light)):
            edges, info = transitions(x)
            key = f"f{f}_{level}_{col}"
            data[key] = np.stack([integrate(signal, edges, f) for signal in (x, y)], axis=1)
            rows.append(dict(khz=f, setting=level, column=col+1, **info))
    table(stage+"_coverage", rows, check)
    out = ROOT/(stage+".npz")
    if not check and not out.exists():
        np.savez_compressed(out, **data)
    with np.load(out) as saved:
        assert set(saved) == set(data)
        for key in saved:
            np.testing.assert_array_equal(saved[key], data[key])
    print(stage, sum(r["kept"] for r in rows), "selected returns to zero")


if __name__ == "__main__":
    reduce(sys.argv[1])

