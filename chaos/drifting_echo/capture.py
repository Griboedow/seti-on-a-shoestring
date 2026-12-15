"""Continuous two-bit GBT excerpts and an interleaved comparison pointing."""
from pathlib import Path
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
SCOUT = HERE.parent/"maser_targets"
sys.path.append(str(SCOUT))
import source as raw

FIELD = ("W3", "HIP9480")
FIRST = {"A":16, "B":48, "C":96}
LINES = ("1665", "1667", "1720")
PLAN = ["design.md", "protocol.md", "detector.py", "capture.py", "survey.py", "simulate.py",
        "development.csv", "../maser_targets/source.py", "../maser_targets/files.csv",
        "../maser_targets/forecast.json", "../maser_targets/results.csv"]
LOCK = ["plan.json", "forecast.json", "A_W3.npz", "A_W3_ranges.csv", "selection.csv"]


def pin(name, files, create=False):
    items = {}
    for key in files:
        b = (HERE/key).read_bytes()
        items[key] = raw.sha(b if key.endswith(".npz") else b.replace(b"\r\n", b"\n"))
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(items, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == items


def write(key, df):
    f = HERE/key
    if f.exists():
        pd.testing.assert_frame_equal(df, pd.read_csv(f), check_exact=False,
                                      check_dtype=False, atol=1e-8, rtol=2e-6)
    else:
        df.to_csv(f, index=False, lineterminator="\n")


def mixers():
    rows = json.loads((SCOUT/"forecast.json").read_text())
    facts = pd.read_csv(SCOUT/"results.csv")
    assert set(facts.loc[facts.usable == 1, "line"].astype(str)) == set(LINES)
    return {r["line"]:r for r in rows if r["line"] in LINES}


def records(field):
    return {int(r["node"]): r for r in raw.read("files.csv") if r["target"] == field}


def jobs(stage, field):
    for node, r in records(field).items():
        channels = sorted({a["channel"] for a in mixers().values() if a["node"] == node})
        for i in range(FIRST[stage], FIRST[stage]+16):
            for ch in [-1, *channels]:
                yield r, i, ch


def path(r, i, ch):
    return SCR/f"{r['id']}_{i}_{ch}.bin"


def fetch(job, offline=False):
    r, i, ch = job
    assert 10 <= i < 128
    start, stop = raw.offsets(r, i, ch)
    f = path(r, i, ch)
    if not f.exists() and not offline:
        for trial in range(5):
            try:
                heads = {"Range":f"bytes={start}-{stop}", "Accept-Encoding":"identity"}
                with requests.get(r["url"], headers=heads, stream=True, timeout=(12, 45)) as response:
                    response.raise_for_status()
                    if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {start}-{stop}/{r['size']}":
                        raise IOError("Expected a complete byte range")
                    blob = response.content
                if len(blob) != stop-start+1:
                    raise IOError("Short observation")
                tmp = f.with_suffix(".part")
                tmp.write_bytes(blob)
                tmp.replace(f)
                break
            except OSError:
                if trial == 4:
                    raise
                time.sleep(2**trial)
    blob = f.read_bytes()
    assert len(blob) == stop-start+1
    packet = raw.header(r, i, blob) if ch < 0 else -1
    return dict(id=int(r["id"]), block=i, channel=ch, first=start, last=stop,
                packet=packet, sha256=raw.sha(blob))


def reduce(stage, field):
    data = {}
    for key, info in mixers().items():
        r = records(field)[info["node"]]
        blocks = [path(r, i, info["channel"]).read_bytes()
                  for i in range(FIRST[stage], FIRST[stage]+16)]
        x = raw.decode(b"".join(blocks), True)
        assert x.shape == (516608*16, 2)
        f = np.array([info[p] for p in ("mixer_hz", "guard1_hz", "guard2_hz")])
        omega = (-2j*np.pi/raw.FS)*f[:, None]
        w = np.exp(omega*np.arange(1024))/1024
        y = np.einsum("tip,fi->fpt", x.reshape(-1, 1024, 2), w, optimize=False)
        y *= np.exp(omega[:, None, :]*1024*np.arange(y.shape[-1]))
        assert y.shape == (3, 2, 8072)
        data[key] = y.astype(np.complex64)
    return data


def load(stage, field):
    with np.load(HERE/f"{stage}_{field}.npz") as f:
        return {key:f[key] for key in LINES}


def acquire(stage, field):
    fit = stage == "A" and field == "W3"
    pin("plan.json", PLAN, fit)
    if not fit:
        pin("lock.json", LOCK)
    SCR.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(fetch, jobs(stage, field)))
    write(f"{stage}_{field}_ranges.csv", pd.DataFrame(rows))
    data = reduce(stage, field)
    f = HERE/f"{stage}_{field}.npz"
    if not f.exists():
        np.savez_compressed(f, **data)
    for k, z in load(stage, field).items():
        np.testing.assert_allclose(data[k], z, rtol=1e-6, atol=2e-8)
    print(stage, field, len(rows), flush=True)
