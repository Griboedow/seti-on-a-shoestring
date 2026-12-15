"""Fresh GBT ranges, old line centers. Keep one copy of each digitization."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
MASERS = HERE.parent/"masers"
sys.path.insert(0, str(MASERS))
sys.path.insert(0, str(MASERS/"fields"))
import intake
import voltage as v

FIT = "fit"
TEST = ("near", "far")
OBS = {FIT: ("A", 16), "near": ("A", 80), "far": ("B", 16), "off": ("OFF", 16)}
TARGETS = {"W1665": (3, 7), "W1667": (3, 7), "W1720": (2, 53), "S1665": (3, 8)}
BASE = 1024
DT = BASE/v.FS
LENGTH = v.N//BASE
FREQ_OFFSETS = np.array([0., -16., 16.])/DT
BLOCKS = 16
INPUT = ["protocol.md", "data.py", "../masers/voltage.py", "../masers/fields/intake.py",
         "../masers/fields/files.csv", "../masers/A_lines.csv", "../masers/B_lines.csv",
         "../masers/fields/A_lines.csv", "../masers/fields/B_OFF_lines.csv"]
PLAN = INPUT+["receiver.py", "search.py"]
FROZEN = ["plan.json", "fit_ranges.csv", "fit_lines.csv", "fit_scores.csv", "forecast.json",
          "fit.npz"]


def save(name, table):
    dest = HERE/name
    if not isinstance(table, pd.DataFrame):
        table = pd.DataFrame(table)
    if dest.exists():
        pd.testing.assert_frame_equal(pd.read_csv(dest, keep_default_na=False), table,
                                      check_dtype=False, check_exact=False, rtol=2e-6, atol=1e-8)
    else:
        table.to_csv(dest, index=False, lineterminator="\n")


def pin(name, files, create=False):
    expected = {}
    for filename in files:
        blob = (HERE/filename).read_bytes()
        if not filename.endswith(".npz"):
            blob = blob.replace(b"\r\n", b"\n")
        expected[filename] = v.sha(blob)
    path = HERE/name
    if create and not path.exists():
        path.write_bytes((json.dumps(expected, indent=2)+"\n").encode())
    assert json.loads(path.read_text()) == expected


def point(name, stage):
    old, _ = OBS[stage]
    node, ch = TARGETS[name]
    if name.startswith("W"):
        assert old != "OFF"
        meta = None
        rows = v.read(MASERS/f"{old}_lines.csv")
    else:
        meta, = [r for r in v.read(MASERS/"fields/files.csv")
                 if r["field"] == "S269" and r["stage"] == old and int(r["node"]) == node]
        origin = "A" if old == "A" else "B_OFF"
        rows = [r for r in v.read(MASERS/f"fields/{origin}_lines.csv")
                if r["field"] == "S269" and r["stage"] == old]
    row, = [r for r in rows if r["line"] == name[1:]]
    return meta, node, ch, float(row["mixer_hz"])


def names(stage):
    return ["S1665"] if stage == "off" else list(TARGETS)


def jobs(stage):
    old, start = OBS[stage]
    seen = set()
    for name in names(stage):
        meta, node, ch, _ = point(name, stage)
        for k in range(start, start+BLOCKS):
            for channel in (-1, ch):
                if meta is None:
                    d = v.spec(old, node, k, channel)
                    fid, url, md5 = d["file_id"], d["url"], d["file_md5"]
                else:
                    fid, url, md5 = int(meta["id"]), meta["url"], meta["md5sum"]
                if (fid, k, channel) in seen:
                    continue
                seen.add((fid, k, channel))
                lo, hi = intake.offsets(k, channel)
                yield dict(stage=stage, field="W3OH" if meta is None else "S269",
                           file_id=fid, node=node, block=k, channel=channel,
                           first=lo, last=hi, url=url, file_md5=md5)


def path(job):
    return SCR/f"{job['file_id']}_{job['block']}_{job['channel']}.bin"


def download(job, offline=False):
    p = path(job)
    first, last = job["first"], job["last"]
    if not p.exists() and not offline:
        for i in range(5):
            try:
                h = {"Range": f"bytes={first}-{last}", "Accept-Encoding": "identity"}
                with requests.get(job["url"], headers=h, stream=True, timeout=(12, 45)) as r:
                    r.raise_for_status()
                    if r.status_code != 206 or r.headers.get("Content-Range") != f"bytes {first}-{last}/{v.SIZE}":
                        raise IOError("Expected exact partial response")
                    b = r.content
                if len(b) != last-first+1:
                    raise IOError("Truncated recording")
                tmp = p.with_suffix(".part")
                tmp.write_bytes(b)
                tmp.replace(p)
                break
            except OSError:
                if i == 4:
                    raise
                time.sleep(2**i)
    blob = p.read_bytes()
    assert len(blob) == last-first+1
    packet = -1
    if job["channel"] < 0:
        k, stage = job["block"], job["stage"]
        if job["field"] == "W3OH":
            packet = v.header(blob, OBS[stage][0], job["node"], k)
        else:
            packet = intake.header(blob, point("S1665", stage)[0], k)
    return dict(**job, packet=packet, sha256=v.sha(blob))


def mix(x, freq):
    """Output axes are band (line, lower & upper flanks), polarization, sample."""
    freq = freq+FREQ_OFFSETS
    phase = (-2j*np.pi/v.FS)*freq[:, None]
    weights = np.exp(phase*np.arange(BASE))/BASE
    y = np.einsum("tip,fi->fpt", x.reshape(-1, BASE, 2), weights, optimize=False)
    y *= np.exp(phase[:, None, :]*BASE*np.arange(LENGTH))
    return y.astype(np.complex64)


def build(stage):
    data, rows = {}, []
    items = list(jobs(stage))
    for name in names(stage):
        meta, node, ch, freq = point(name, stage)
        sets = [j for j in items if j["node"] == node and j["channel"] == ch]
        assert len(sets) == BLOCKS
        y = []
        for j in sets:
            x = np.fromfile(path(j), dtype=np.int8).reshape(v.N, 2, 2).astype(np.float32)
            y.append(mix(x[..., 0]+1j*x[..., 1], freq))
        z = np.stack(y, axis=2)
        power = np.mean(abs(z)**2, axis=(1, 2, 3), dtype=float)
        data[name] = z
        rows.append(dict(name=name, mixer=freq, line=power[0], lower=power[1], upper=power[2],
                         contrast=power[0]/power[1:].mean()))
    return data, pd.DataFrame(rows)


def acquire(stage):
    pin("plan.json", PLAN, stage == FIT)
    if stage != FIT:
        pin("lock.json", FROZEN)
    SCR.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(download, jobs(stage)))
    save(stage+"_ranges.csv", rows)
    data, lines = build(stage)
    save(stage+"_lines.csv", lines)
    f = HERE/(stage+".npz")
    if not f.exists():
        np.savez_compressed(f, **data)
    with np.load(f) as existing:
        for k, z in data.items():
            np.testing.assert_allclose(z, existing[k], rtol=1e-6, atol=2e-5)
    print(stage, len(rows), lines[["name", "contrast"]].round(3).to_dict("records"), flush=True)
