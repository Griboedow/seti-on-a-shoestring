"""Retrieve only selected measurements and store compact voltage gates."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import io
import json
import re
import struct
import sys
import time
import zipfile
import zlib

import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT/"scratch"
BASE = "https://data.4tu.nl/file/30caa1da-2cc3-4f61-b1da-6b8efce8bed2/"
FILES = {6: ("f2d8c3e9-74a4-43d1-bd55-27a521d08736", 500650734),
         7: ("23192e40-9512-4678-be84-81652fa06666", 587453990)}
TAIL = 1 << 21
CURRENT = {"A": [49.0], "B": [49.4, 49.8, 50.2, 50.6, 51.0]}
LEVELS = [8, 10, 20]
SHIFTS = [-50, -25, 0, 25, 50]
GATES = [-1500, -50, 0, 100, 200, 250, 350, 1500]
ORIGIN = [1750., 7317.6]
PATTERN = re.compile(r"^Fig\.[67]/ISOA ([0-9.]+) VSA -1\.2 [^/]+/VOA ([0-9.]+) dB(input|output)(?:, run (\d))?\.npy$")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def pin(file, names, create=False):
    data = {}
    for key in names:
        b = (ROOT/key).read_bytes()
        data[key] = digest(b if key.endswith(".npz") else b.replace(b"\r\n", b"\n"))
    f = ROOT/file
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == data


def part(fig, start, stop):
    key, size = FILES[fig]
    for n in range(4):
        try:
            with requests.get(BASE+key, headers={"Range": f"bytes={start}-{stop-1}"},
                              stream=True, timeout=(15, 50)) as r:
                r.raise_for_status()
                if r.status_code == 206 and r.headers.get("Content-Range") == f"bytes {start}-{stop-1}/{size}":
                    return r.content
        except requests.RequestException:
            if n == 3:
                raise
        time.sleep(2**n)
    raise RuntimeError("Expected archive range unavailable")


def directory(fig, check):
    size = FILES[fig][1]
    f = SCR/f"{fig}_tail.bin"
    if not check and not f.exists():
        f.write_bytes(part(fig, size-TAIL, size))
    raw = f.read_bytes()
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        records = z.infolist()
    assert len(records) == {6: 3094, 7: 5960}[fig]
    found = {}
    for j, member in enumerate(records):
        m = PATTERN.fullmatch(member.filename)
        if m:
            cur, level, port, run = m.groups()
            label = (float(cur), float(level), int(port == "output"), int(run or 0))
            assert label not in found
            found[label] = (j, size-TAIL+member.header_offset, member)
    return found, digest(raw)


def gate(raw, port, count):
    t, y = np.load(io.BytesIO(raw), allow_pickle=False)
    assert len(t) == {100: 20002, 2: 4002}[count] and np.all(np.diff(t) > 0)
    times = (ORIGIN[port]+10000.*np.arange(count)[:, None, None, None]
             + np.array(SHIFTS)[None, :, None, None] + np.array(GATES)[None, None, :, None]
             + np.linspace(-50, 50, 5))
    assert times.min() >= 0 and times.max() < t[-1]*1.e12
    return ((np.interp(times, t*1.e12, y).mean(-1)-np.median(y))*1e3).astype(np.float32)


def group(args):
    fig, current, level, members, check = args
    nr, nc = (1, 100) if fig == 6 else (3, 2)
    items = [(port, run, *members[current, level, port, run]) for port in range(2) for run in range(nr)]
    names = [SCR/f"{fig}_{j}.raw" for _, _, j, _, _ in items]
    if not check and not all(f.exists() for f in names):
        lo = min(a for _, _, _, a, _ in items)
        hi = max(a+m.compress_size+1024 for _, _, _, a, m in items)
        blob = part(fig, lo, hi)
        for f, (_, _, _, a, m) in zip(names, items):
            pos = a-lo
            assert blob[pos:pos+4] == b"PK\x03\x04" and m.compress_type == zipfile.ZIP_DEFLATED
            k, extra = struct.unpack_from("<HH", blob, pos+26)
            assert blob[pos+30:pos+30+k].decode() == m.filename
            first = pos+30+k+extra
            raw = zlib.decompress(blob[first:first+m.compress_size], -15)
            assert zlib.crc32(raw) == m.CRC
            if not f.exists():
                f.write_bytes(raw)
    values = np.empty((nr, nc, 2, len(SHIFTS), len(GATES)), dtype=np.float32)
    info = []
    for f, (port, run, j, a, m) in zip(names, items):
        raw = f.read_bytes()
        assert len(raw) == m.file_size and zlib.crc32(raw) == m.CRC
        values[run, :, port] = gate(raw, port, nc)
        info.append(dict(figure=fig, index=j, member=m.filename, sha256=digest(raw)))
    return f"f{fig}_{current:.1f}_{level}", values, info


def build(stage, check=False):
    if stage == "B":
        from score import FROZEN
        pin("lock.json", FROZEN)
    if not check:
        SCR.mkdir(exist_ok=True)
    data, meta, jobs = {}, {"directories": {}, "members": []}, []
    for fig in FILES:
        members, checksum = directory(fig, check)
        meta["directories"][str(fig)] = checksum
        jobs.extend((fig, c, level, members, check) for c in CURRENT[stage] for level in LEVELS)
    with ThreadPoolExecutor(3) as pool:
        for key, values, info in pool.map(group, jobs):
            data[key] = values
            meta["members"].extend(info)
    mf, npz = ROOT/f"{stage}_manifest.json", ROOT/f"{stage}_gates.npz"
    if not check and not mf.exists():
        mf.write_bytes((json.dumps(meta, indent=2)+"\n").encode())
    assert json.loads(mf.read_text()) == meta
    if not check and not npz.exists():
        np.savez_compressed(npz, **data)
    with np.load(npz) as old:
        assert set(old) == set(data)
        for key in data:
            np.testing.assert_array_equal(old[key], data[key])
    print(stage, len(meta["members"]), "verified waveform members")


if __name__ == "__main__":
    build(sys.argv[1])

