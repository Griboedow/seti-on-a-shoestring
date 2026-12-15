"""Recompute the detector, check gap handling and optionally regenerate the Stokes sums."""
import argparse
import json
import sys
import numpy as np
from study import run, cases, HERE
from exposure import BURSTS, data, weights, split, products
from receiver import TAU, at_order


def raw():
    sys.path.insert(0, str(HERE.parent / "repeat_sky"))
    import phases
    sys.path.pop(0)
    # This reads the ignored local bundle. Nothing is downloaded or replaced.
    records = json.loads((phases.FRB / "archive.json").read_text())
    seen = set()
    with np.load(HERE.parent / "repeat_sky" / "linear.npz", allow_pickle=False) as saved:
        for name, stokes, meta in phases.frb.load():
            if meta != records[name]:
                raise ValueError(f"{name} archive provenance mismatch")
            seen.add(name)
            # Fixed local coordinates, using explicit masks and the FIRST part
            # of the published off interval for normalization.
            on = {"B1": 937, "B2": 937, "B3": 3437}[name]
            left, right = phases.frb.OFF[name]
            indices = [i for i in range(128) if i not in phases.frb.BAD[name]]
            for j in (0, 1):
                clean = indices[j::2]
                cal = stokes[:3, clean, left:left+1125].astype(float)
                scale = cal[0].std(axis=1, keepdims=True)
                center = cal[1:].mean(axis=2, keepdims=True)
                target = []
                for t in (on, right-1875):
                    a = stokes[1:3, clean, t:t+1875].astype(float) - center
                    target.append(((a[0]+1j*a[1]) / scale).sum(axis=0))
                np.testing.assert_allclose(target, saved[f"{name}_{j}"], rtol=2e-10, atol=2e-10)
    if seen != set(BURSTS):
        raise ValueError("Missing calibrated burst")
    print("Archive, masks, calibration, all on and off Stokes sums verified.")


def direct(x, w, cut, m):
    # Independent angular sums, explicitly skipping any pair whose INTERIOR
    # crosses a missing sample or whose endpoints straddle the split.
    angle = np.angle(x)
    out = {}
    for part, (start, stop) in enumerate(((0, cut), (cut, len(w)))):
        moment = {}
        for d in (1, 2):
            ii = np.array([i for i in range(start, stop-d) if np.all(w[i:i+d+1] > 0)])
            wt = np.array([min(w[i:i+d+1]) for i in ii])
            combined = (2**d * angle[:, ii] - angle[:, ii+d])*m
            moment[d] = np.average(np.exp(1j*combined), axis=1, weights=wt)
        if part == 0:
            phi = np.angle(moment[1])
        for key, d in (("one", 1), ("two", 2)):
            out[f"{key}_{part}"] = (moment[d]*np.exp(-1j*(2**d-1)*phi)).real.min()
        out[f"width_{part}"] = max(np.abs(np.average(
            np.exp(1j*q*m*angle[:, start:stop]), axis=1, weights=w[start:stop])).max()
                                   for q in (1, 2, 4))
    a, b = np.floor((angle - phi[:, None]/m)*m/TAU).astype(int) % m
    shift = max(range(m), key=lambda h: w[:cut][(a[:cut]-b[:cut]) % m == h].sum())
    a, b = a[cut:], (b[cut:]+shift) % m
    histogram = lambda v: np.array([w[cut:][v == h].sum() for h in range(m)]) / w[cut:].sum()
    pa, pb = histogram(a), histogram(b)
    out.update(shift=shift, agreement=np.average(a == b, weights=w[cut:]),
               expected=pa @ pb, largest=max(pa.max(), pb.max()))
    return out


def checks():
    # An isolated center gap kills BOTH adjacent pairs and all three triples.
    _, pairs, triples = products(np.array([1., .8, 0., 1., .2]))
    np.testing.assert_allclose(pairs, [.8, 0., 0., .2])
    np.testing.assert_array_equal(triples, np.zeros(3))
    for j, (name, x, off) in enumerate(data()):
        w, sigma = weights(x, off)
        cut = split(w)
        for m in (2, 4, 8, 13, 16):
            ref = direct(x, w, cut, m)
            stats, _ = at_order(np.angle(x)[None], w, cut, m)
            for key, expected in ref.items():
                np.testing.assert_allclose(stats[key], expected, atol=5e-12, rtol=1e-12)
            if m not in (2, 4, 8):
                continue
            draws, _, _ = cases(x, off, sigma, m, j)
            # A true-order doubling sequence cancels from each lag product
            # apart from a constant origin. This makes the replay margins dependent.
            replay, _ = at_order(draws["full"], w, cut, m)
            for key in ("one_0", "two_0", "one_1", "two_1"):
                np.testing.assert_allclose(replay[key], ref[key], atol=2e-11, rtol=0.)
            rotation = (4*draws["quarter"] - draws["full"])/3
            original = x * np.exp(1j*(rotation-np.angle(x.sum(axis=1))[:, None]))
            np.testing.assert_allclose(original, abs(x)*np.exp(1j*draws["full"]),
                                       rtol=1e-10, atol=1e-10)
            np.testing.assert_allclose(weights(original[0], off)[0], w, atol=1e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Also use the cached calibrated Nançay release.")
    if parser.parse_args().raw:
        raw()
    run()
    checks()
    print("Verified exposures, direct angle sums, labels, controls and 720 joint trials.")
