"""Validate the deep pulse stacks one bundle at a time and expose memory-mapped data."""

import csv
import hashlib
import io
import json
import struct
import sys
import time
import zlib
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "scratch" / "meer"


def _records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return {r["name"]: r for r in csv.DictReader(stream)}


SAMPLE = _records(HERE / "sample.csv")
CATALOG = _records(HERE / "catalog.csv") if (HERE / "catalog.csv").exists() else {}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def available(cache=CACHE):
    """Names with fully decoded and validated pulse stacks."""
    path = Path(cache)
    return sorted(
        name
        for name in SAMPLE
        if (path / (name + ".ok")).is_file()
        and (path / (name + ".npy")).is_file()
        and (path / (name + ".json")).is_file()
    )


def _members(stream, size):
    while stream.tell() < size:
        h = stream.read(30)
        require(len(h) == 30, "truncated ZIP header")
        m = struct.unpack("<4s5H3I2H", h)
        require(m[0] == b"PK\x03\x04" and not (m[2] & 9), "unexpected ZIP layout")
        name = stream.read(m[9]).decode()
        stream.seek(m[10], 1)
        require(
            stream.tell() + m[7] <= size and m[3] in (0, 8),
            "bad ZIP extent or compression",
        )
        block = stream.read(m[7])
        body = zlib.decompress(block, -15) if m[3] == 8 else block
        require(
            zlib.crc32(body) == m[6] and len(body) == m[8], "ZIP CRC or size differs"
        )
        yield name, body


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def _decode(r, cache):
    name = r["name"]
    src = cache / (name + ".segment")
    size = int(r["end"]) - int(r["start"])
    require(src.stat().st_size == size, "wrong range size")
    n = int(r["rotations"])
    out = cache / (name + ".npy")
    temp = cache / (name + ".tmp.npy")
    a = np.lib.format.open_memmap(temp, mode="w+", dtype="<f4", shape=(n, 4, 1024))
    times = np.full(n, np.nan)
    meta = None
    starts = []
    with src.open("rb") as stream:
        for fn, blob in _members(stream, size):
            require(f"/{name}/{r['utc']}/1284/single/" in fn, "path mismatch")
            if fn.endswith("/pipeline_info.json"):
                meta = json.loads(blob)
            if not fn.endswith(".spCF"):
                continue
            first, last = map(int, fn[:-5].rsplit("_", 1)[1].split("-"))
            require(
                0 <= first <= last < n and np.isnan(times[first : last + 1]).all(),
                "bad or overlapping bundle",
            )
            starts.append(first)
            with fits.open(io.BytesIO(blob), memmap=False) as hd:
                h, d = hd[0].header, hd["SUBINT"].data
                require(
                    hd["SUBINT"].header["POL_TYPE"].strip() == "IQUV",
                    "wrong polarizations",
                )
                require(np.all(d["DAT_WTS"] > 0), "flagged rotation")
                require(
                    d["DATA"].shape == (last - first + 1, 4, 1, 1024),
                    "wrong profile dimensions",
                )
                t = (
                    h["STT_IMJD"] * 86400.0
                    + h["STT_SMJD"]
                    + h["STT_OFFS"]
                    + d["OFFS_SUB"]
                )
                times[first : last + 1] = t
                st = d["DATA"][:, :, 0, :].astype(np.float32)
                st *= d["DAT_SCL"][:, :, None]
                st += d["DAT_OFFS"][:, :, None]
                require(np.isfinite(st).all(), "nonfinite profile")
                a[first : last + 1] = st
    require(
        len(starts) == int(r["bundles"])
        and int(starts != sorted(starts)) == int(r["reordered"]),
        "bundle list mismatch",
    )
    require(
        meta is not None
        and meta["psr"]["name"] == name
        and meta["input_data"]["utc"] == r["utc"],
        "metadata mismatch",
    )
    require(
        n == meta["npulses"] and np.isfinite(times).all(), "rotation count mismatch"
    )
    dt = np.diff(times)
    period = float(np.median(dt))
    require(period > 0 and np.max(np.abs(dt / period - 1)) < 0.01, "sample timing gap")
    for gate in ("on", "off"):
        mask = np.asarray(meta["windows"][gate], float)
        require(
            mask.size
            and mask.ndim == 2
            and mask.shape[1] == 2
            and np.isfinite(mask).all(),
            "missing or invalid gates",
        )
    meta["period_s"] = period
    a.flush()
    del a
    temp.replace(out)
    (cache / (name + ".json")).write_text(json.dumps(meta), encoding="utf-8")
    return meta


def validate(cache, name):
    cache = Path(cache)
    raw = cache / (name + ".segment")
    marker = cache / (name + ".ok")
    row = dict(
        SAMPLE[name],
        sha256=digest(raw),
        status="ok",
        reason="",
        period_s="",
        on="",
        off="",
    )
    require(
        not CATALOG.get(name, {}).get("sha256")
        or row["sha256"] == CATALOG[name]["sha256"],
        "checksum mismatch",
    )
    try:
        meta = _decode(row, cache)
        row.update(
            period_s=meta["period_s"],
            on=json.dumps(meta["windows"]["on"]),
            off=json.dumps(meta["windows"]["off"]),
        )
    except (ValueError, KeyError, IndexError) as e:
        row.update(status="excluded", reason=str(e))
        marker = cache / (name + ".excluded")
    tmp = marker.with_suffix(".validating")
    tmp.write_text(row["sha256"])
    tmp.replace(marker)
    return row


def read_stack(name, cache=CACHE):
    """Return read-only float32 [rotations,4,1024] in I,Q,U,V order and metadata."""
    cache = Path(cache)
    if name not in SAMPLE:
        raise KeyError(name)
    src = cache / (name + ".npy")
    marker = cache / (name + ".ok")
    path = cache / (name + ".json")
    if not (marker.exists() and src.exists() and path.exists()):
        row = validate(cache, name)
        require(row["status"] == "ok", row["reason"])
    if name in CATALOG:
        require(marker.read_text() == CATALOG[name]["sha256"], "cache stamp mismatch")
    meta = json.loads(path.read_text(encoding="utf-8"))
    data = np.load(src, allow_pickle=False, mmap_mode="r")
    require(
        data.shape == (int(SAMPLE[name]["rotations"]), 4, 1024)
        and data.dtype == np.dtype("<f4"),
        "cache shape mismatch",
    )
    return data, meta


def main(cache, watch=False):
    found = {}
    while len(found) < len(SAMPLE):
        for name in SAMPLE:
            if name in found or not (cache / (name + ".segment")).is_file():
                continue
            row = validate(cache, name)
            found[name] = row
            print(len(found), name, row["status"], row["reason"], flush=True)
        if len(found) == len(SAMPLE):
            break
        if not watch:
            raise ValueError(f"{len(SAMPLE) - len(found)} missing segments")
        time.sleep(2)
    table = io.StringIO(newline="")
    writer = csv.DictWriter(
        table, fieldnames=found[next(iter(SAMPLE))].keys(), lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(found[k] for k in SAMPLE)
    path = HERE / "catalog.csv"
    if path.exists():
        require(
            table.getvalue() == path.read_text(encoding="utf-8"),
            "Rebuilt catalog differs",
        )
    else:
        path.write_bytes(table.getvalue().encode("utf-8"))


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--watch"]
    main(Path(args[0]) if args else CACHE, "--watch" in sys.argv)
