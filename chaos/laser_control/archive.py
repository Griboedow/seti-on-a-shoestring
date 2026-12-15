"""Retrieve only nine measured input/output pairs from the larger Zenodo archive."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import struct
import time
import zipfile
import zlib

import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT/"scratch"
NAME = "time_series_recorded_from_plugboard_realization.zip"
URL = f"https://zenodo.org/records/15847167/files/{NAME}"
SIZE, TAIL = 403471190, 65536
MEMBERS = {9: "10_chaos2", 10: "10_periodic", 11: "10_reference",
           13: "15_reference", 14: "15_chaos2", 15: "15_periodic",
           17: "05_reference", 18: "05_chaos2", 19: "05_periodic"}
ALIASES = {11: 41, 13: 42, 17: 43}
PILOT = ["sources.md", "archive.py", "manifest.json", "drive.npz", "pilot.npz"]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pin(name, files, create=False):
    data = {}
    for key in files:
        b = (ROOT/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        data[key] = sha(b)
    f = ROOT/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == data


def part(a, b):
    urls = (URL, URL+"?download=1", f"https://zenodo.org/api/records/15847167/files/{NAME}/content")
    for trial in range(6):
        try:
            r = requests.get(urls[trial % 3], headers={"Range": f"bytes={a}-{b-1}"}, timeout=(15, 60))
            r.raise_for_status()
            if r.status_code == 206 and r.headers.get("Content-Range") == f"bytes {a}-{b-1}/{SIZE}":
                return r.content
        except requests.RequestException as exc:
            print(type(exc).__name__, a, b, flush=True)
        time.sleep(2**trial)
    raise RuntimeError(f"No valid byte range {a} to {b}")


def directory(fetch):
    tail = SCR/"tail.bin"
    if fetch and not tail.exists():
        tail.write_bytes(part(SIZE-TAIL, SIZE))
    raw = tail.read_bytes()
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members = z.infolist()
    assert len(members) == 109
    for i, j in ALIASES.items():
        a, b = members[i], members[j]
        assert a.CRC == b.CRC and a.file_size == b.file_size and "EEG_Uc1" in b.filename
    return raw, members


def access(i, row, fetch):
    f = SCR/f"{i}.csv"
    a = SIZE-TAIL+row.header_offset
    if fetch and not f.exists():
        blob = part(a, a+row.compress_size+1024)
        assert blob[:4] == b"PK\x03\x04" and row.compress_type == zipfile.ZIP_DEFLATED
        k, q = struct.unpack_from("<HH", blob, 26)
        assert blob[30:30+k].decode() == row.filename
        begin = 30+k+q
        raw = zlib.decompress(blob[begin:begin+row.compress_size], -15)
        assert zlib.crc32(raw) == row.CRC
        f.write_bytes(raw)
    raw = f.read_bytes()
    assert len(raw) == row.file_size and zlib.crc32(raw) == row.CRC
    assert b"tInc = 1.000000e-04" in raw[:70]
    return raw, a


def bundle(name, data, check):
    f = ROOT/name
    if not check and not f.exists():
        np.savez_compressed(f, **data)
    with np.load(f) as old:
        assert set(old) == set(data)
        for key in data:
            np.testing.assert_array_equal(old[key], data[key])


def reduce(stage, check=False):
    if stage == "holdout":
        from receiver import FROZEN
        pin("lock.json", FROZEN)
    if not check:
        SCR.mkdir(exist_ok=True)
    raw, members = directory(not check)
    info = {"url": URL, "bytes": SIZE, "tail_sha256": sha(raw), "records": {}}
    drives, early, later = {}, {}, {}
    for i, label in MEMBERS.items():
        row = members[i]
        blob, a = access(i, row, not check)
        print(label, row.filename, flush=True)
        record = dict(index=i, member=row.filename, offset=a, crc32=row.CRC, sha256=sha(blob))
        if i in ALIASES:
            record["same_crc_as"] = members[ALIASES[i]].filename
        info["records"][label] = record
        def col(j, n=None):
            data = np.loadtxt(io.BytesIO(blob), delimiter=",", skiprows=1, usecols=j, max_rows=n)
            return data.reshape(-1, 100).mean(1).astype(np.float32)
        drives[label] = col(0)
        early[label] = col(1, 200000)
        assert drives[label].shape == (10000,) and early[label].shape == (2000,)
        if stage == "holdout":
            later[label] = col(1)[2000:]
    target = ROOT/"manifest.json"
    if not check and not target.exists():
        target.write_bytes((json.dumps(info, indent=2)+"\n").encode())
    assert json.loads(target.read_text()) == info
    bundle("drive.npz", drives, check)
    bundle("pilot.npz", early, check)
    pin("pilot.json", PILOT, not check)
    if stage == "holdout":
        bundle("later.npz", later, check)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("pilot", "holdout"))
    reduce(p.parse_args().stage)

