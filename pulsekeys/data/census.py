"""Read and validate the ordered, frequency-averaged MeerKAT IQUV profiles."""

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


def _records(file):
    with file.open(encoding="utf-8", newline="") as stream:
        return {r["name"]: r for r in csv.DictReader(stream)}


SAMPLE = _records(HERE / "sample.csv")
CATALOG = _records(HERE / "catalog.csv") if (HERE / "catalog.csv").exists() else {}


def available(cache):
    """Names of validated targets whose original byte ranges are present."""
    path = Path(cache)
    return sorted(
        k
        for k in SAMPLE
        if (path / (k + ".segment")).is_file()
        and (
            CATALOG[k]["status"] == "ok"
            if k in CATALOG
            else (path / (k + ".ok")).is_file()
        )
    )


def require(test, reason):
    if not test:
        raise ValueError(reason)


def _members(data):
    pos = 0
    while pos < len(data):
        m = struct.unpack_from("<4s5H3I2H", data, pos)
        require(m[0] == b"PK\x03\x04" and not (m[2] & 9), "unexpected ZIP layout")
        fn = data[pos + 30 : pos + 30 + m[9]].decode()
        start = pos + 30 + m[9] + m[10]
        pos = start + m[7]
        require(pos <= len(data) and m[3] in (0, 8), "bad ZIP compression or extent")
        raw = data[start:pos]
        content = zlib.decompress(raw, -15) if m[3] == 8 else raw
        require(
            zlib.crc32(content) == m[6] and len(content) == m[8],
            "ZIP CRC or size differs",
        )
        yield fn, content


def _decode(name, data):
    r = SAMPLE[name]
    require(len(data) == int(r["end"]) - int(r["start"]), "wrong range size")
    series = []
    times = []
    n = 0
    meta = None
    for fn, blob in _members(data):
        require(f"/{name}/{r['utc']}/1284/single/" in fn, "path mismatch")
        if fn.endswith("/pipeline_info.json"):
            meta = json.loads(blob)
        if not fn.endswith(".spCF"):
            continue
        first, last = map(int, fn[:-5].rsplit("_", 1)[1].split("-"))
        require(first == n, "noncontiguous filenames")
        with fits.open(io.BytesIO(blob), memmap=False) as hd:
            h, d = hd[0].header, hd["SUBINT"].data
            require(
                hd["SUBINT"].header["POL_TYPE"].strip() == "IQUV", "wrong polarizations"
            )
            require(np.all(d["DAT_WTS"] > 0), "flagged rotation")
            t = h["STT_IMJD"] * 86400.0 + h["STT_SMJD"] + h["STT_OFFS"] + d["OFFS_SUB"]
            times.append(t.copy())
            require(
                d["DATA"].shape == (last - first + 1, 4, 1, 1024),
                "wrong profile dimensions",
            )
            st = d["DATA"][:, :, 0, :].astype(np.float32)
            st *= d["DAT_SCL"][:, :, None]
            st += d["DAT_OFFS"][:, :, None]
            series.append(st)
            n += len(st)
    require(
        meta is not None
        and meta["psr"]["name"] == name
        and meta["input_data"]["utc"] == r["utc"],
        "metadata mismatch",
    )
    require(n == meta["npulses"] == int(r["rotations"]), "rotation count mismatch")
    dt = np.diff(np.concatenate(times))
    period = float(np.median(dt))
    require(period > 0 and np.max(np.abs(dt / period - 1)) < 0.01, "sample timing gap")
    a = np.concatenate(series, axis=0)
    require(
        np.isfinite(a).all() and meta["windows"]["on"] and meta["windows"]["off"],
        "bad values or missing gates",
    )
    meta["period_s"] = period
    return a, meta


def read_stack(name, cache):
    """Return float32 [rotations, 4, 1024] in I,Q,U,V order and pipeline metadata."""
    if name not in SAMPLE:
        raise KeyError(name)
    data = (Path(cache) / (name + ".segment")).read_bytes()
    if name in CATALOG and CATALOG[name].get("sha256"):
        require(
            hashlib.sha256(data).hexdigest() == CATALOG[name]["sha256"],
            "checksum mismatch",
        )
    return _decode(name, data)


def validate(cache, name):
    f = cache / (name + ".segment")
    raw = f.read_bytes()
    row = dict(
        SAMPLE[name],
        sha256=hashlib.sha256(raw).hexdigest(),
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
        _, meta = _decode(name, raw)
        row.update(
            period_s=meta["period_s"],
            on=json.dumps(meta["windows"]["on"]),
            off=json.dumps(meta["windows"]["off"]),
        )
    except (ValueError, KeyError, IndexError) as e:
        row.update(status="excluded", reason=str(e))
    marker = cache / (name + (".ok" if row["status"] == "ok" else ".excluded"))
    marker.write_text(row["sha256"])
    return row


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
    main(Path(sys.argv[1]), "--watch" in sys.argv)
