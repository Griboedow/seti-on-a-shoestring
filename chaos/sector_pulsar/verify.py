"""Recompute all sky positions and synthetic trials, with optional raw verification."""
import argparse
import csv
import json
import numpy as np
from study import rows, OUTPUTS
from audit import audit
from reduce import reduction, pin
from receiver import HERE, TARGETS, scan, rivals, ranking, SPINS, waveforms


def direct(fields):
    """Independent angle arithmetic on every field and control, for all 16 orders."""
    r = scan(fields)
    f = fields.astype(complex)
    d = np.angle(f)
    power = (f.real**2+f.imag**2).mean(axis=-1)
    ratio = power[:, :, 0]/power[:, :, 1]
    raw = abs(np.exp(1j*d[:, :, 0]).mean(axis=-1))
    np.testing.assert_allclose(r["ratio"][:, :, 0], ratio, atol=1e-12)
    np.testing.assert_allclose(r["raw"][:, :, 0], raw, atol=1e-12)
    for h in range(16):
        t = d*(h+1)
        u = np.exp(1j*(2*t[..., :-1]-t[..., 1:])).mean(axis=-1)
        v = np.exp(1j*(4*t[..., :-2]-t[..., 2:])).mean(axis=-1)
        axis = np.angle(u[:, 0, 0])[:, None]
        a = (u[:, :, 0]*np.exp(-1j*axis)).real
        b = (v[:, :, 0]*np.exp(-3j*axis)).real
        oa, ob = abs(u[:, :, 1]), abs(v[:, :, 1])
        w = np.maximum.reduce([abs(np.exp(1j*q*t[:, :, 0]).mean(axis=-1)) for q in (1, 2, 4)])
        for k, val in (("a", a), ("b", b), ("off_a", oa), ("off_b", ob), ("width", w)):
            np.testing.assert_allclose(r[k][:, :, h], val, atol=1e-10)
        ok = ((ratio >= 2) & (raw <= .40) & (w <= .25) & (a >= .35) & (b >= .18)
              & (a >= oa+.15) & (b >= ob+.15))
        np.testing.assert_array_equal(ok, r["ok"][:, :, h])


def schedules():
    assert SPINS.shape == (3, 32) and np.all(np.diff(SPINS, axis=1) == 1)
    for m in (2, 4, 8, 11):
        name, _, theta, k, alpha = next(waveforms(m, 0))
        assert name == "double" and theta.shape == (64, 3, 32)
        d = m*(theta-alpha)
        for h in (1, 2):
            np.testing.assert_allclose(np.exp(1j*(2**h*d[..., :-h]-d[..., h:])), 1, atol=1e-12)
        np.testing.assert_array_equal(np.floor(d/(2*np.pi)).astype(int) % m, k)
    # A discovered bin may itself be an injection position. A tied rival
    # then comes from a different index, and no candidate is also possible.
    ids = TARGETS[:3]
    r = dict(pick=np.array([1, 1, 0]), score=np.array([.65, .65, -np.inf]))
    assert np.array_equal(ranking(r, ids), np.argsort(ids[:2]))
    values, bins = rivals(r, ids)
    assert np.all(values == .65)
    assert bins[0] == ids[1] and bins[1] == ids[0] and np.all(bins[2:] == min(ids[:2]))
    r["pick"][:] = 0
    values, bins = rivals(r, ids)
    assert np.isneginf(values).all() and (bins == -1).all()


def check(raw=False):
    pin("outputs.json", OUTPUTS)
    bins, fields = reduction(raw)
    direct(fields)
    schedules()
    tables = rows()
    for key, result in tables.items():
        with (HERE/key).open() as fp:
            original = list(csv.DictReader(fp))
        for x, y in zip(result, original, strict=True):
            assert list(x) == list(y)
            for name, value in x.items():
                if isinstance(value, (float, np.floating)):
                    np.testing.assert_allclose(value, float(y[name]), atol=1e-10, rtol=1e-10)
                else:
                    assert str(value) == y[name]
    extra = audit()
    orig = json.loads((HERE/"audit.json").read_text())
    np.testing.assert_allclose(extra["shuffled"].pop("strongest"),
                               orig["shuffled"].pop("strongest"), atol=1e-12)
    assert extra == orig
    for row in tables["sensitivity.csv"]+extra["order11"]:
        assert row["trials"] == 256
        assert row["exact"] + row["lost_lower"] + row["lost_rival"] == row["grid_all"]
        assert row["grid_all"] <= row["grid_spread"] <= row["grid_core"] <= row["trials"]
        assert row["exact"]+row["harmonic"]+row["single"] <= row["passed"] <= row["acquired"]
        assert row["correct"] <= row["labels"] and row["exact_correct"] <= 64*row["exact"]
    assert len(tables["sensitivity.csv"]) == 33 and len(extra["order11"]) == 4
    print(len(bins), "G bins, 16 orders, 37 replay settings and 256 permutations verified",
          "including cached voltages" if raw else "offline")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="also hash and reduce the local voltage ranges")
    check(parser.parse_args().raw)
