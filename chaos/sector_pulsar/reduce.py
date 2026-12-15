"""Regenerate compact measurements from existing, read-only CAMRAS ranges."""
import csv
import hashlib
import json
import sys
import numpy as np
from receiver import HERE, MAP, REF, TARGETS, RMS, SPINS, scan, forecast

sys.path.insert(0, str(MAP))
import ranges

PLAN = ["protocol.md", "receiver.py", "reduce.py", "../sector_reference/angles.py",
        "../pulsar_map/ranges.py", "../pulsar_map/forecast.json"] + [
            "../pulsar_field/"+s for s in ("acquire.py", "field.py", "pilot.py", "second.py",
                                          "pilot.json", "gate_check.csv")
        ] + ["../pulsar_map/"+s+"_"+tail for s in "GHI" for tail in ("ranges.csv", "noise.npy")]
LOCK = ["plan.json", "G.npz", "forecast.json"]


def pin(name, names, create=False):
    data = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if key.endswith((".py", ".md", ".csv", ".json")):
            b = b.replace(b"\r\n", b"\n")
        data[key] = hashlib.sha256(b).hexdigest()
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2, sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text()) == data, name


def receipts(stage, raw=False):
    f = MAP/f"{stage}_ranges.csv"
    intervals = []
    with f.open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 64
    jobs = ranges.acquire.jobs(stage, ranges.longitude())
    for item, (name, start, count) in zip(rows, jobs, strict=True):
        assert item["name"] == name
        lo, hi = int(item["first"]), int(item["last"])
        assert (lo, hi) == (2*start, 2*(start+count)-1)
        assert 0 <= lo < hi < ranges.acquire.SIZE
        intervals.append((lo, hi))
        if raw:
            b = (ranges.acquire.SCR/f"{name}.bin").read_bytes()
            assert len(b) == hi-lo+1 and hashlib.sha256(b).hexdigest() == item["sha256"]
    return intervals


def selected(ratio, noise):
    assert noise.shape == ranges.COARSE.shape and ratio.shape == (len(noise)*ranges.T,)
    assert np.isfinite(ratio).all() and np.isfinite(noise).all() and (noise > 0).all()
    med = np.median(noise)
    keep = (noise >= .25*med) & (noise <= 4*med)
    assert ranges.COARSE[~keep].tolist() == REF["excluded"]
    mask = np.repeat(keep, ranges.T)
    ids = np.flatnonzero(mask & (ratio >= 2))
    assert (len(mask), len(ids)) == (REF["bins"], REF["ratio_bins"])
    assert mask[TARGETS].all() and len(set(TARGETS)) == 64
    np.testing.assert_allclose(np.sqrt(noise[TARGETS//ranges.T]), RMS, rtol=2e-6)
    return ids


def extract(stage, ids=None):
    receipts(stage, raw=True)
    full = ranges.load(stage, ranges.longitude())
    np.testing.assert_allclose(full[:, :, TARGETS], np.load(MAP/f"{stage}_noise.npy"),
                               rtol=2e-5, atol=1e-3)
    result = {}
    if stage == "G":
        power = (abs(full)**2).mean(axis=1, dtype=float)
        noise = power[1].reshape(-1, ranges.T).mean(axis=1)
        ratio = power[0]/power[1]
        ids = selected(ratio, noise)
        assert np.array_equal(ids, selected(ratio.astype("f4"), noise))
        result.update(ratio=ratio.astype("f4"), noise=noise, bins=ids)
    assert ids is not None
    result.update(field=full[:, :, ids].transpose(2, 0, 1).copy())
    return result


def create():
    pin("plan.json", PLAN)
    f = HERE/"G.npz"
    if not f.exists():
        np.savez_compressed(f, **extract("G"))
    with np.load(f) as g:
        ids = selected(g["ratio"], g["noise"])
        assert np.array_equal(ids, g["bins"])
        stats = scan(g["field"][:, None])
        rank = forecast(stats, ids)
    out = HERE/"forecast.json"
    if not out.exists():
        out.write_bytes((json.dumps(rank, indent=2)+"\n").encode())
    assert json.loads(out.read_text()) == rank
    pin("lock.json", LOCK, create=True)
    print("G", len(ids), "discovery forecasts", len(rank), "primary", rank[:1], flush=True)
    f = HERE/"HI.npz"
    if not f.exists():
        np.savez_compressed(f, **{s: extract(s, ids)["field"] for s in "HI"})
    print("H/I coefficients saved", flush=True)


def reduction(raw=False):
    pin("plan.json", PLAN)
    pin("lock.json", LOCK)
    assert np.array_equal(list(ranges.STAGES.values()), SPINS[:, 0])
    intervals = sorted(pair for s in "GHI" for pair in receipts(s))
    assert all(a[1] < b[0] for a, b in zip(intervals, intervals[1:]))
    with np.load(HERE/"G.npz") as g, np.load(HERE/"HI.npz") as hi:
        ids = selected(g["ratio"], g["noise"])
        assert np.array_equal(ids, g["bins"])
        fields = np.stack([g["field"], hi["H"], hi["I"]], axis=1)
        assert fields.shape == (len(ids), 3, 2, 32)
        assert fields.dtype == np.complex64
        power = (abs(g["field"])**2).mean(axis=2, dtype=float)
        np.testing.assert_allclose(power[:, 0]/power[:, 1], g["ratio"][ids], rtol=1e-6)
        if raw:
            for j, stage in enumerate("GHI"):
                x = extract(stage, ids)
                np.testing.assert_allclose(x["field"], fields[:, j], rtol=2e-5, atol=1e-3)
                if j == 0:
                    assert np.array_equal(x["bins"], ids)
                    for key in ("ratio", "noise"):
                        np.testing.assert_allclose(x[key], g[key], rtol=2e-5)
    return ids, fields


if __name__ == "__main__":
    if sys.argv[1:] == ["--plan"]:
        pin("plan.json", PLAN, create=True)
    elif not sys.argv[1:]:
        create()
    else:
        raise SystemExit("usage: python reduce.py [--plan]")
