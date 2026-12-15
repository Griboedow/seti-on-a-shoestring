"""Reduce the two published, separately dedispersed B2 products to mean profiles."""
from pathlib import Path
import hashlib
import json
import sys
import tarfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "source_phase"))
import intensity as nrt
sys.path.pop(0)

WB = "pcn037_15_1us_2MHz_StokesI_DM219377_cor_Wb.ar"
WB_SHA = "b39568e301390816936174907bf9806a4ba7a26f254d64af1ce5414bebbd4397"
W_OFF = [(100, 64000), (120000, 240000)]
N_OFF = [nrt.OFF["B2"]]
BANDS = {"low": (1240, 1332), "high": (1400, 1700)}
PLAN = ["protocol.md", "implementation.md", "reduction.py", "compare.py",
        "../source_phase/intensity.py"]


def pin(create=False):
    rec = {path: hashlib.sha256((HERE/path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
           for path in PLAN}
    write_json("import_fix.json", rec, create)


def write_json(name, data, create=False):
    path = HERE / name
    if create and not path.exists():
        path.write_bytes((json.dumps(data, indent=2, sort_keys=True) + "\n").encode())
    assert json.loads(path.read_text(encoding="utf-8")) == data


def standardized(x, intervals):
    off = np.concatenate([x[..., a:b] for a, b in intervals], axis=-1)
    sigma = off.std(axis=-1, keepdims=True)
    assert np.all(sigma > 0) and np.isfinite(x).all()
    return (x - off.mean(axis=-1, keepdims=True)) / sigma


def wb_member(prefix=False):
    # Early local work can read a complete member from the first ranges.
    # A full raw audit always checks the publisher's archive digest.
    if prefix:
        data = (HERE / "scratch" / WB).read_bytes()
    else:
        import retrieve
        retrieve.check(retrieve.TARGET)
        with tarfile.open(retrieve.TARGET, "r|gz") as archive:
            for m in archive:
                if Path(m.name).name == WB and m.isfile() and m.size == 33558072:
                    data = archive.extractfile(m).read()
                    break
            else:
                raise ValueError("Missing 1 us archive")
    assert hashlib.sha256(data).hexdigest() == WB_SHA
    return data


def wb_profile(data):
    # Fixed TimerArchive layout for this file, not a general archive reader.
    dtype = np.dtype([("center", ">f4"), ("nbin", ">i4"), ("pol", ">i4"),
                      ("weight", ">f4"), ("scale", ">f4"), ("offset", ">f4"),
                      ("samples", ">u2", 262144)])
    ch = np.frombuffer(data, dtype=dtype, offset=1336 + 12 * 64)
    assert len(ch) == 64 and (ch["nbin"] == 262144).all() and (ch["pol"] == 0).all()
    assert abs(np.frombuffer(data, dtype=">f4", count=1, offset=192)[0] - 219.377) < 1.e-4
    np.testing.assert_array_equal(ch["center"], 1334 - 2*np.arange(64))
    lo, hi = BANDS["low"]
    ix = np.flatnonzero((ch["center"] >= lo) & (ch["center"] <= hi) & (ch["weight"] > 0))
    assert np.all(ch["weight"][ix] == 1) and np.all(ch["scale"][ix] > 0)
    y = ch["samples"][ix].astype(float) / ch["scale"][ix,None] + ch["offset"][ix,None]
    z = standardized(y, W_OFF).sum(axis=0)
    return standardized(z, W_OFF), ch["center"][ix].tolist()


def raw(prefix=False):
    out, meta = {}, {}
    for burst, x, info in nrt.load():
        if burst != "B2":
            continue
        assert info == json.loads((nrt.HERE/"archive.json").read_text())["B2"]
        y = nrt.normalize(burst, x[:1])[0]
        freq = 1738 - 4*np.arange(128)
        good = np.sort(np.hstack(nrt.bands("B2")))
        for key, (lo, hi) in BANDS.items():
            idx = good[(freq[good] >= lo) & (freq[good] <= hi)]
            out[key] = standardized(y[idx].sum(axis=0), N_OFF)
            meta[key] = freq[idx].tolist()
    out["wb"], meta["wb"] = wb_profile(wb_member(prefix))
    meta.update(wb_file=WB, wb_sha256=WB_SHA, nrt_burst="B2")
    return out, meta


def profiles(create=False, audit=False, prefix=False):
    pin()
    path = HERE / "profiles.npz"
    if create or audit:
        data, info = raw(prefix)
        write_json("channels.json", info, create)
        if create and not path.exists():
            np.savez_compressed(path, **data)
    with np.load(path, allow_pickle=False) as archive:
        values = dict(archive)
    assert {k: len(v) for k, v in values.items()} == {"low": 14250, "high": 14250, "wb": 262144}
    for k, v in values.items():
        assert np.isfinite(v).all()
        if create or audit:
            np.testing.assert_allclose(v, data[k], rtol=2.e-9, atol=2.e-9)
    return values


if __name__ == "__main__":
    if "--lock" in sys.argv:
        pin(create=True)
    else:
        profiles(create=True, prefix="--prefix" in sys.argv)
