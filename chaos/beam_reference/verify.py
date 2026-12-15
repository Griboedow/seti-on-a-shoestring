"""Audit the archived contrasts offline. Pass --raw for the Figshare replay."""
import argparse
import csv
from hashlib import sha256
import json

import numpy as np

from measure import F0, REF, ROOT, SLOTS, pack, project, read, summarize
from revisit import revisit
from score import scores


def table(name):
    with (ROOT/name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def check_rows(rows, target):
    assert len(rows) == len(target)
    for result, expected in zip(rows, target):
        assert not result.keys()-expected.keys()
        for k, s in expected.items():
            value = result.get(k, "")
            if isinstance(value, str):
                assert value == s, (k, value, s)
            else:
                np.testing.assert_allclose(value, float(s), rtol=2e-8, atol=1e-10)


def prove():
    rng = np.random.default_rng(59114)
    n = 400
    p = rng.uniform(-np.pi, np.pi, (n, 4))
    c, x = rng.normal(size=(2, n))
    path = [x]
    for j in [1, 2, 3]:
        path.append(np.angle(np.exp(1j*(p[:, j]+c-2*path[-1]))))
    q = np.stack(path, axis=1)
    # Independent reference, independent slope, arbitrary jumps between 1:3 branches.
    ordinary = (p+c[:, None]+2*np.pi*rng.integers(3, size=p.shape))/3
    q += rng.normal(size=(n, 1))*np.arange(4)
    ordinary += rng.normal(size=(n, 1))*np.arange(4)
    p += rng.normal(size=(n, 1))*np.arange(4)
    def u(x):
        return np.exp(1j*x)
    def r(a):
        return u(a[:, 0])**2*u(a[:, 3])/u(a[:, 1])**3
    p0, p1, p2, p3 = u(p).T
    nref = p1*p3/p2**2
    lref = p0**2*p3/p1**3
    np.testing.assert_allclose(r(q), nref, atol=1e-12)
    np.testing.assert_allclose(r(ordinary)**3, lref, atol=1e-12)
    jerk = p3*p1**3/(p2**3*p0)
    np.testing.assert_allclose(abs(nref**3-lref), 2*abs(jerk.imag), atol=1e-12)
    opt = (nref**3-lref)/abs(nref**3-lref)
    np.testing.assert_allclose((opt.conj()*(nref**3-lref)).real, 2*abs(jerk.imag), atol=1e-12)
    j = np.arange(4)
    smooth = rng.normal(size=(n, 3)) @ np.stack([np.ones(4), j, j*j])
    a = pack(q[:, SLOTS], np.stack([smooth]*3))[0]
    np.testing.assert_allclose(u(a[1]), u(a[2]), atol=1e-12)
    # Measured waveform recovery on synthetic data with nonuniform timestamps.
    t = np.arange(1000)/10000+rng.uniform(-1e-6, 1e-6, 1000)
    for h in (1, 3):
        arg = 2*np.pi*22.4*t
        y = np.column_stack((.44*np.cos(arg+.4), 1.7*np.cos(3*arg-.25),
                             .1*np.sin(h*arg), .8*np.sin(3*arg+.5)))
        f, z = project(t, y, .05, h)
        np.testing.assert_allclose(f, 22.4, atol=2e-5)
        offset = 2*np.pi*(22.4-F0)*.05
        np.testing.assert_allclose(z[0, 0], .44*u(offset+.4), atol=1e-6)
        np.testing.assert_allclose(z[1, 1], 1.7*u(3*offset-.25), atol=1e-6)


def audit(archives, rows):
    support = {int(r["record"]): r for r in table("support.csv")}
    for record, d in support.items():
        def iv(key):
            return int(d[key])
        assert iv("samples") == 4000*iv("groups")+iv("unused")
        assert 0 <= iv("unused") < 4000
        assert iv("groups") >= iv("high_groups") >= iv("command_groups") >= iv("sensor_groups")
        assert iv("strong")+iv("faint")+iv("other") == iv("sensor_groups")
        for state in ("strong", "faint"):
            name = f"r{record}_{state}"
            if not iv(state):
                assert name not in archives
                continue
            assert archives[name].shape == (3, 10, iv(state))
            assert np.isfinite(archives[name]).all()
    for row in rows:
        rec, label, ref = row["record"], row["panel"], row["reference"]
        a = archives[f"r{rec}_{label}"][REF.index(ref)]
        r, d0, d1 = np.exp(1j*a[:3])
        n, l = d1**3, d0**2*d1
        np.testing.assert_allclose(row["bound"], abs(n-l).mean(), atol=1e-12)
        assert abs(row["doubler"]-row["lock"]) <= row["bound"]+1e-12
        for model, ph in (("doubler", n), ("lock", l)):
            np.testing.assert_allclose(row[model], np.real(r**3/ph).mean(), atol=1e-12)
        if ref != "input" or label != "strong":
            continue
        for model, scale in (("doubler", 1), ("lock", 1/3)):
            hits = 0
            for sign in (-1, 1):
                e = sign*np.pi/6
                signal = (r*np.exp(1j*scale*e))**3
                dn = abs(signal-n*np.exp(3j*e))**2
                dl = abs(signal-l*np.exp(1j*e))**2
                hits += np.count_nonzero((dl-dn if model == "doubler" else dn-dl) > 2e-12)
            assert hits == row[model+"_hits"]
        assert row["simulated_trials"] == 2*len(r)
        if rec in (6, 7):
            assert row["groups"] >= 32 and row["increment"] >= .95 and row["corrected"] >= .95
            assert row["bound"] < .10
            assert min(row["doubler_hits"], row["lock_hits"]) >= .9*row["simulated_trials"]
            faint = next(x for x in rows if x["record"] == rec and x["panel"] == "faint"
                         and x["reference"] == "input")
            assert faint["groups"] >= 8 and faint["ordinary"] < row["ordinary"]
    for row in table("amplitude.csv"):
        if row["panel"] == "low_strong":
            assert int(row["ticks"]) >= 8 and float(row["input_ratio"]) < .01
            assert float(row["force_ratio"]) > 1 and float(row["force_lock"]) > .9


def replay(archives, digests):
    headers, stats, follow = [], [], []
    for key in (4, 6, 7):
        t, y = read(key)
        name = f"rec1_{key:03d}.mat"
        assert sha256((ROOT/"scratch"/name).read_bytes()).hexdigest() == digests["raw"][name]
        header, rows, data = summarize(key, t, y)
        headers.append(header)
        stats.extend(rows)
        for tag, values in data.items():
            np.testing.assert_allclose(values, archives[tag], atol=1e-8, rtol=1e-8)
        if key != 4:
            follow.extend(revisit(key, t, y))
    check_rows(headers, table("support.csv"))
    check_rows(stats, table("amplitude.csv"))
    check_rows(follow, table("revisit.csv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    digests = json.loads((ROOT/"digests.json").read_bytes())
    for name, digest in digests["files"].items():
        data = (ROOT/name).read_bytes()
        if not name.endswith(".npz"):
            data = data.replace(b"\r\n", b"\n")
        assert sha256(data).hexdigest() == digest, name
    prove()
    rows = scores()
    check_rows(rows, table("phase.csv"))
    with np.load(ROOT/"contrasts.npz") as archives:
        audit(archives, rows)
        if args.raw:
            replay(archives, digests)
    print("OK: phase algebra, timing, support, contrasts, controls and simulations"
          + (" with all three waveform replays" if args.raw else " offline"))
