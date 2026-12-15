"""Independent phasor, nonoverlap and real-photon checks for the reference experiment."""
import hashlib
import json
import sys

import numpy as np

from extract import (OLD, P0, PDET, PREVIOUS, PTIME, QDET, QTIME, extract,
                     photons, table)
from study import HERE, angles, coverage, groups, inputs, pin, reproduce


def unit(x):
    return x/abs(x)


def compare(x, y):
    np.testing.assert_allclose(x, y, atol=2e-10, rtol=0)


def signal(q):
    a, b, d = unit(q).transpose(2, 0, 1)
    return a**2*b.conj()**3*d


def reference(p):
    a, b, c = unit(p).transpose(2, 0, 1)
    return a*b.conj()**2*c


def forward(a, rng, delta, sign):
    n = len(a["tick"])
    # Affine readout errors are independent for each packet, arm and channel.
    def affine(slots):
        c, b = rng.uniform(-np.pi, np.pi, (2, n, 2, 1))
        return c+b*np.asarray(slots)
    initial, c = rng.uniform(-np.pi, np.pi, (2, n))
    drive = rng.uniform(-np.pi, np.pi, (n, 3))
    x = [initial]
    for j in range(3):
        d = sign*delta if j == 1 else 0
        x.append((-2*(x[-1]+d)+c+drive[:, j]) % (2*np.pi))
    phases = np.column_stack(x)[:, None, QTIME]
    q = a["q"]*np.exp(1j*(phases+affine(QTIME)))
    p = a["p"]*np.exp(1j*(drive[:, None]+affine(PTIME)))
    predicted = signal(q)*reference(p).conj()
    # The only signal-channel values used are slots 0, 1 and 3.
    expected = signal(a["q"])*reference(a["p"]).conj()*np.exp(4j*sign*delta)
    compare(predicted, expected)
    # A rigid translation changes the unobserved q2 as well as both
    # measured reference moments. Only the latter enter either contrast.
    p, clock = a["p"].copy(), a["clock"].copy()
    shift = 2*sign*delta/3
    p[..., 1] *= np.exp(3j*shift)
    clock[..., 1] *= np.exp(1j*shift)
    compare(signal(a["q"])*reference(p).conj(), expected)
    compare((reference(clock)/reference(a["clock"]))**3, np.exp(-4j*sign*delta))
    return {"third": predicted, "clock": signal(a["q"])*reference(clock).conj()**3,
            "exact_reference": signal(q)*np.exp(-1j*(drive @ np.array([1, -2, 1])))[:, None]}


def audit_packets(row, a, old):
    key, stage = row["obsid"], row["stage"]
    blocks = [r for r in table(OLD/(stage+"_blocks.csv"))
              if r["obsid"] == key and r["usable"] == "1"]
    expected = [(int(r["offset"]), t) for r in blocks for t in range(0, int(r["spins"])-3, 4)]
    assert expected == list(zip(a["block"], a["tick"]))
    ids = np.stack((a["block"], a["tick"]), axis=1)
    seen = set()
    for b, t in ids:
        for detector in QDET+PDET:
            for j in QTIME if detector in QDET else PTIME:
                k = (b, t+j, detector)
                assert k not in seen
                seen.add(k)
    # Only one reference sample per detector and spin is charged, in either model.
    assert sorted(PDET+QDET) == [0, 1, 2, 3] and 2 not in QTIME
    which = old["b"+key]
    n = old["n"+key]
    for j, b in enumerate(blocks):
        t = a["tick"][a["block"] == int(b["offset"])]
        for field, role in (("nq", QTIME), ("np", PTIME)):
            available = n[which == j][t[:, None]+role].transpose(0, 2, 1)
            assert np.all(a[field][a["block"] == int(b["offset"])] <= available)
    info, panels = coverage(a)
    for mask in panels.values():
        idx, shift = groups(a["block"], mask)
        np.testing.assert_equal(np.sort(shift), idx)
        assert np.all(shift != idx) and np.all(a["block"][idx] == a["block"][shift])
    assert info["complete"] == len(ids)
    assert np.all(np.abs(a["p"]) <= a["np"]+1e-10)
    r, refs = angles(a)
    compare(np.exp(1j*r), signal(a["q"]))
    compare(np.exp(1j*refs["third"]), reference(a["p"]))
    compare(np.exp(1j*refs["clock"]), reference(a["clock"])**3)


def check_sky(row, a):
    _, shift = groups(a["block"], np.ones(len(a["tick"]), dtype=bool))
    r = signal(a["q"])
    for item in table(HERE/"sky.csv"):
        if item["obsid"] != row["obsid"] or item["panel"] != "all":
            continue
        p = reference(a["p"]) if item["reference"] == "third" else reference(a["clock"])**3
        z = r*p.conj()
        control = r*p[shift].conj()
        for arm in (0, 1):
            compare(z[:, arm].real.mean(), float(item[f"cos_arm{arm}"]))
            compare(control[:, arm].real.mean(), float(item[f"shifted_arm{arm}"]))
        compare((z.imag[:, 0]*z.imag[:, 1] > 0).mean(), float(item["agreement"]))
        compare((z**2).real.mean(axis=0).min(), float(item["cos2"]))
        compare(abs((z**4).real.mean(axis=0)).max(), float(item["cos4"]))


def check_trials():
    pin()
    rng = np.random.default_rng(21699)
    saved = table(HERE/"sensitivity.csv")
    with np.load(PREVIOUS/"moments.npz", allow_pickle=False) as old:
        for row, a in inputs():
            audit_packets(row, a, old)
            check_sky(row, a)
            for denom in (32, 16):
                trials = [forward(a, rng, np.pi/denom, sign) for sign in (-1, 1)]
                for k in trials[0]:
                    ok = np.vstack((trials[0][k].imag < 0, trials[1][k].imag >= 0))
                    ref = next(x for x in saved if x["obsid"] == row["obsid"]
                               and x["panel"] == "all" and x["reference"] == k
                               and float(x["kick_deg"]) == 180/denom)
                    compare(ok.all(axis=1).mean(), float(ref["joint"]))
                    compare(ok.mean(axis=0), [float(ref["arm0"]), float(ref["arm1"])])


def raw_shift():
    # Independently apply the smaller shift on the actual slot-2 photons, at
    # both tested harmonic numbers. Use exact GTI boundaries for every packet.
    delta = np.pi/32
    for row, a in inputs():
        t, d, gti = photons(row)
        blocks = table(OLD/(row["stage"]+"_blocks.csv"))
        rows = [r for r in blocks if r["obsid"] == row["obsid"]]
        for r in rows:
            if r["usable"] != "1":
                continue
            lo, hi = gti[int(r["gti"])]
            count = sum(j["gti"] == r["gti"] for j in rows)
            edges = np.linspace(lo, hi, count+1)
            start = edges[np.argmin(abs(edges-float(r["start"])))]
            period = P0[row["name"]]/(1+np.linspace(-.003, .003, 121)[int(r["frequency_index"])])
            idx = np.flatnonzero(a["block"] == int(r["offset"]))
            for packet in idx:
                tick = int(a["tick"][packet])+2
                t0 = float(r["phase_shift"])+tick
                left, right = np.searchsorted(t, start+period*(t0+np.array([0, 1])))
                phase = ((t[left:right]-start)/period-t0)*2*np.pi
                for arm, det in enumerate(PDET):
                    y = phase[d[left:right] == det]
                    assert len(y) == a["np"][packet, arm, 1]
                    for sign in (-1, 1):
                        angle = 2*delta*sign/3
                        translated = (y+angle) % (2*np.pi)
                        for field, h in (("p", 3), ("clock", 1)):
                            predicted = a[field][packet, arm, 1]*np.exp(1j*h*angle)
                            compare(np.exp(1j*h*translated).sum(), predicted)
    print("Both rigid signs reproduced directly on slot-2 reference photons.")


def receipt(create=False):
    items = ["packets.npz", "exposure.csv", "sky.csv", "sensitivity.csv"]
    rec = {k: hashlib.sha256((HERE/k).read_bytes() if k.endswith("npz") else
                             (HERE/k).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for k in items}
    path = HERE/"outputs.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec, sort_keys=True, indent=2)+"\n").encode())
    assert json.loads(path.read_text()) == rec


if __name__ == "__main__":
    check_trials()
    reproduce()
    if "--raw" in sys.argv:
        extract()
        raw_shift()
    receipt(create="--record" in sys.argv)
    print("Packet separation, matched budgets, both signs and the drive identity checked.")
