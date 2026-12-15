"""Check same-phase stimulation at the two longer wavelengths on a third day."""
from concurrent.futures import ThreadPoolExecutor
import io
import json
import re
import sys
import struct
import zlib
import zipfile

import numpy as np
from archive import FILES, CURRENT, SCR, TAIL, ROOT, part, digest, pin
from score import table, OUTPUTS

FILES[10] = ("6c6866d6-5ada-4f67-9a10-d10029d0e00f", 105160081)
FROZEN = ["receipt.json", "wavelength.md", "wavelength.py", "A_light.json", "A_light.npz", "A_light.csv"]
FINAL = ["light_lock.json", "B_light.json", "B_light.npz", "B_light.csv"]
RUNS = (0, 9, 15)


def classify(a, current):
    wavelengths = a[f"{current:.1f}_wave"]
    data = {"mA": current}
    for run in RUNS:
        peaks = a[f"{current:.1f}_{run}"]
        data[f"nm_{run}"] = wavelengths[run]
        data[f"input_mV_{run}"] = np.median(peaks[0])
        data[f"output_mV_{run}"] = np.median(peaks[1])
        data[f"fires_{run}"] = np.sum(peaks[1] >= 35.)
        data[f"empty_{run}"] = np.sum(peaks[2] >= 35.)
    ratio = data["input_mV_15"]/data["input_mV_9"]
    diff = (data["fires_9"]-data["fires_15"])/200
    data.update(ratio=ratio, difference=diff,
                passes=int(ratio >= 1.05 and wavelengths[15]-wavelengths[9] >= 1.5
                           and diff >= .1 and max(data["empty_9"], data["empty_15"]) <= 10))
    return data


def get(job):
    j, member, check = job
    f = SCR/f"10_{j}.raw"
    if not check and not f.exists():
        lo = FILES[10][1]-TAIL+member.header_offset
        blob = part(10, lo, lo+member.compress_size+1024)
        assert blob[:4] == b"PK\x03\x04"
        k, q = struct.unpack_from("<HH", blob, 26)
        assert blob[30:30+k].decode() == member.filename
        start = 30+k+q
        raw = zlib.decompress(blob[start:start+member.compress_size], -15)
        assert zlib.crc32(raw) == member.CRC
        f.write_bytes(raw)
    raw = f.read_bytes()
    assert len(raw) == member.file_size and zlib.crc32(raw) == member.CRC
    return np.load(io.BytesIO(raw), allow_pickle=False), dict(index=j, member=member.filename, sha256=digest(raw))


def peak(series, start):
    t, y = series
    assert len(t) == 40002 and np.all(np.diff(t) > 0) and abs(t[-1]-2e-6) < 1e-12
    grid = 10000*np.arange(200)[:, None]+np.arange(start, start+1401, 25)
    return np.interp(grid, t*1e12, (y-np.median(y))*1e3).max(axis=1)


def acquire(stage, check=False):
    pin("receipt.json", OUTPUTS)
    if stage == "B":
        pin("light_lock.json", FROZEN)
    tail = SCR/"10_tail.bin"
    if not check and not tail.exists():
        tail.write_bytes(part(10, FILES[10][1]-TAIL, FILES[10][1]))
    with zipfile.ZipFile(io.BytesIO(tail.read_bytes())) as z:
        records = z.infolist()
    assert len(records) == 602
    names, jobs = [], []
    for current in CURRENT[stage]:
        for j, member in enumerate(records):
            p = member.filename
            if not p.startswith(f"Fig.10/ISOA {current:.1f} VSA -1.2 "):
                continue
            match = re.search(r"/(Injected|Output) light run (0|9|15)\.npy$", p)
            if match or p.endswith("/peak wvlsrun 15.npy"):
                jobs.append((j, member, check))
                names.append((current, *match.groups()) if match else (current, "wave"))
    assert len(jobs) == 7*len(CURRENT[stage])
    with ThreadPoolExecutor(3) as pool:
        arrays, info = zip(*pool.map(get, jobs))
    parts = dict(zip(names, arrays))
    data = {}
    for c in CURRENT[stage]:
        data[f"{c:.1f}_wave"] = parts[c, "wave"]
        assert parts[c, "wave"].shape == (16,)
        for i in RUNS:
            u, y = parts[c, "Injected", str(i)], parts[c, "Output", str(i)]
            data[f"{c:.1f}_{i}"] = np.stack((peak(u, 1000), peak(y, 6800), peak(y, 3800)))
    mf = ROOT/f"{stage}_light.json"
    store = dict(directory_sha256=digest(tail.read_bytes()), records=list(info))
    if not check and not mf.exists():
        mf.write_bytes((json.dumps(store, indent=2)+"\n").encode())
    assert json.loads(mf.read_text()) == store
    target = ROOT/f"{stage}_light.npz"
    if not check and not target.exists():
        np.savez_compressed(target, **data)
    with np.load(target) as old:
        assert set(data) == set(old)
        for key in data:
            np.testing.assert_array_equal(old[key], data[key])


def scores(stage, check=False):
    with np.load(ROOT/f"{stage}_light.npz") as data:
        return table(stage+"_light", [classify(data, c) for c in CURRENT[stage]], check)


if __name__ == "__main__":
    stage = sys.argv[1]
    acquire(stage)
    result = scores(stage)
    if stage == "A":
        pin("light_lock.json", FROZEN, True)
    elif stage == "B":
        pin("light_receipt.json", FINAL, True)
    print(result.round(3).to_string(index=False))

