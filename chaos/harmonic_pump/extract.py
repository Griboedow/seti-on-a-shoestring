"""Rebuild unbinned NICER moment sums on nonoverlapping four-spin packets."""
import csv
import hashlib
import itertools
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"xray_pulses"
PREVIOUS = HERE.parent/"spin_harmonics"
P0 = {"Her_X-1": 1.2377, "Cen_X-3": 4.794}
QDET, PDET = [0, 3], [2, 1]
QTIME, PTIME = [0, 1, 3], [1, 2, 3]


def table(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def metadata():
    return table(OLD/"selection.csv")


def photons(row):
    from astropy.io import fits

    obsid, stage = row["obsid"], row["stage"]
    manifest = table(OLD/(stage+"_manifest.csv"))
    path = OLD/"scratch"/(obsid+".evt.gz")
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    assert digest == next(r["sha256"] for r in manifest if r["obsid"] == obsid)
    with fits.open(path, memmap=False) as ff:
        e, g = ff["EVENTS"], ff["GTI"]
        assert e.header["OBJECT"] == row["name"]
        assert e.header["TIMESYS"] == "TT" and e.header["TIMEUNIT"] == "s"
        pi = e.data["PI"]
        use = (pi >= 100) & (pi < 1000)
        t = e.data["TIME"][use]+e.header.get("TIMEZERO", 0)
        d = e.data["DET_ID"][use].astype(int) % 4
        gti = np.column_stack((g.data["START"], g.data["STOP"]))+g.header.get("TIMEZERO", 0)
    assert np.all(t[:-1] <= t[1:]) and np.all(gti[1:, 0] >= gti[:-1, 1])
    return t, d, gti


def selected(a, which, slots):
    """Select the assigned 3 reads in each arm, even if the last packet is partial."""
    n = len(a)//4
    return a[:4*n].reshape(n, 4, 4)[:, slots][:, :, which].transpose(0, 2, 1)


def block(row, t, d, start, stop, nominal, prior):
    spins, offset = int(row["spins"]), int(row["offset"])
    assert abs(float(row["start"])-start) < 2e-6 and abs(float(row["stop"])-stop) < 2e-6
    period = nominal/(1+np.linspace(-.003, .003, 121)[int(row["frequency_index"])])
    assert abs(period-float(row["period"])) < 1e-12
    i, j = np.searchsorted(t, (start, stop))
    x = (t[i:j]-start)/period-float(row["phase_shift"])
    keep = (x >= 0) & (x < spins)
    x, det = x[keep], d[i:j][keep]
    assert len(x) == int(row["counts"])
    spin = np.floor(x).astype(int)
    key = 4*spin+det
    code = np.floor(16*x).astype(int)*2+det % 2
    bins = np.bincount(code, minlength=32*spins).reshape(spins, 16, 2).transpose(0, 2, 1)
    np.testing.assert_array_equal(bins, prior[offset:offset+spins])

    def sums(values=None):
        return np.bincount(key, weights=values, minlength=4*spins).reshape(spins, 4)

    y = (x-spin)*(2*np.pi)
    count = sums()
    h1 = sums(np.cos(y))+1j*sums(np.sin(y))
    h3 = sums(np.cos(3*y))+1j*sums(np.sin(3*y))
    assert count.sum() == len(x)
    return dict(q=selected(h1, QDET, QTIME), p=selected(h3, PDET, PTIME),
                clock=selected(h1, PDET, PTIME), nq=selected(count, QDET, QTIME),
                np=selected(count, PDET, PTIME), tick=4*np.arange(spins//4),
                block=np.full(spins//4, offset)), h1[:, :2]+h1[:, 2:], count[:, :2]+count[:, 2:]


def visit(row):
    name, obsid, stage = row["name"], row["obsid"], row["stage"]
    t, det, gti = photons(row)
    blocks = [r for r in table(OLD/(stage+"_blocks.csv")) if r["obsid"] == obsid]
    with np.load(OLD/(stage+"_pulses.npz"), allow_pickle=False) as data:
        prior = data["pulses"]
    nominal = P0[name]
    parts, summed, counts = [], [], []
    for g, rows in itertools.groupby(blocks, key=lambda a: int(a["gti"])):
        rows = list(rows)
        lo, hi = gti[g]
        edges = np.linspace(lo, hi, int(np.ceil((hi-lo)/(160*nominal)))+1)
        assert len(edges) == len(rows)+1
        for a, b, r in zip(edges, edges[1:], rows):
            if r["usable"] != "1":
                continue
            result, h1, n = block(r, t, det, a, b, nominal, prior)
            parts.append(result)
            summed.append(h1)
            counts.append(n)
    with np.load(PREVIOUS/"moments.npz", allow_pickle=False) as old:
        np.testing.assert_allclose(np.concatenate(summed), old["z"+obsid][..., 0],
                                   atol=1e-9, rtol=1e-11)
        np.testing.assert_array_equal(np.concatenate(counts), old["n"+obsid])
    return {obsid+"_"+k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def extract(create=False):
    data = {}
    for row in metadata():
        data.update(visit(row))
    dest = HERE/"packets.npz"
    if create and not dest.exists():
        np.savez_compressed(dest, **data)
    with np.load(dest, allow_pickle=False) as old:
        assert set(old) == set(data)
        for k, v in data.items():
            np.testing.assert_allclose(old[k], v, rtol=1e-11, atol=1e-9)
    print("All seven event digests, histograms, spin fundamentals and packet sums checked.")
