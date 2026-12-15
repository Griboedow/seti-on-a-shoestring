"""Frozen selection, measured sky and replay comparisons for FRB 20220912A."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import csv
import importlib.util
import math
import numpy as np
from lock import HERE, check
from exposure import BURSTS, N, data, selection, split, weights
from receiver import NTRIAL, ORDERS, TAU, at_order, choose, oracle

spec = importlib.util.spec_from_file_location("grid_reference", HERE.parent / "sector_reference" / "angles.py")
angles = importlib.util.module_from_spec(spec)
spec.loader.exec_module(angles)
MODES = ("ideal", "quarter", "full", "zero", "different", "independent", "counter",
         "noise", "all_cells", "threshold")
READABLE = {"ideal", "quarter", "full", "noise", "all_cells", "threshold"}


def save(name, rows, write=False):
    f = HERE / (name + ".csv")
    if write and not f.exists():
        with f.open("w", newline="") as out:
            writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with f.open(newline="") as src:
        for i, (new, old) in enumerate(zip(rows, csv.DictReader(src), strict=True)):
            if new.keys() != old.keys():
                raise ValueError(f"{name} column mismatch")
            for key, v in new.items():
                if isinstance(v, (float, np.floating)):
                    ok = math.isclose(v, float(old[key]), abs_tol=1e-10, rel_tol=1e-10)
                else:
                    ok = old[key] == ("" if v is None else str(v))
                if not ok:
                    raise ValueError(f"{name} row {i} {key} mismatch")


def cases(x, off, sigma, m, j):
    # Same PCG64 draws and 52-bit fractional windows as sector_sky, NRT index 1.
    rng = np.random.default_rng([40219, 1, m, j])
    u = angles.fractions(rng.integers(2, size=(NTRIAL, 1, N+51)))
    k = rng.integers(m, size=(NTRIAL, 2, N))
    axis = rng.uniform(-np.pi, np.pi, size=(NTRIAL, 2, 1))
    jitter = np.deg2rad(rng.normal(size=(NTRIAL, 2, N)))
    err = np.angle(x*x.sum(axis=1, keepdims=True).conj())
    shared = axis + (TAU/m)*(k[:, :1] + u)
    pos = rng.random((NTRIAL, 1, N))
    start = rng.integers(31, size=(NTRIAL, 1, 1))
    seq = angles.fractions(angles.WORD[(np.arange(N+51) + start) % 31])
    counter = (np.arange(N) + rng.integers(m, size=(NTRIAL, 1, 1))) % m
    signal = np.sqrt(np.maximum(0., abs(x)**2 - 2*sigma**2))
    values = dict(ideal=shared+jitter, quarter=shared+.25*err, full=shared+err,
                  zero=axis+(TAU/m)*u+jitter, different=axis+(TAU/m)*(k+u)+jitter,
                  independent=axis+(TAU/m)*(k[:, :1]+pos)+jitter,
                  counter=axis+(TAU/m)*(counter+seq)+jitter,
                  noise=np.angle(signal*np.exp(1j*shared)+off))
    values["all_cells"] = values["threshold"] = values["full"]
    return values, axis, k[:, :1]


def windows(mode, visits):
    for name, x, off, wt, sigma, cut in visits:
        if mode == "all_cells":
            wt = np.ones_like(wt)
        elif mode == "threshold":
            wt = (wt > 0).astype(float)
        yield wt, cut


def observed(visits):
    rows, outcome, blanks = [], [], {}
    for scheme in ("full", "all_cells", "threshold"):
        gates = list(windows(scheme, visits))
        totals = {}
        for track in ("sky", "blank", "reverse"):
            passes = np.ones(len(ORDERS), bool)
            for j, ((name, x, off, *_), (w, cut)) in enumerate(zip(visits, gates, strict=True)):
                y = np.angle(off if track == "blank" else x)[None]
                if track == "reverse":
                    y, w = y[..., ::-1], w[::-1]
                    cut = split(w)
                results = [at_order(y, w, cut, m)[0] for m in ORDERS]
                if not j and track == "sky":
                    chosen = int(choose(np.array([r["early"][0] for r in results])[None])[0])
                for i, r in enumerate(results):
                    passes[i] &= r["passed"][0]
                    rows.append(dict(scheme=scheme, track=track, burst=name, m=i+2, cut=cut,
                                     **{k: v[0] for k, v in r.items()}))
            totals[track] = passes
        blanks[scheme] = totals["blank"]
        accepted = totals["sky"] & ~totals["reverse"] & ~totals["blank"]
        outcome.append(dict(scheme=scheme, chosen=chosen, sky_orders=int(totals["sky"].sum()),
                            reverse_orders=int(totals["reverse"].sum()), blank_orders=int(totals["blank"].sum()),
                            accepted=bool(chosen and accepted[chosen-2])))
    return rows, outcome, blanks


def replay(m, visits, blanks):
    draws = [cases(x, off, sigma, m, j) for j, (_, x, off, _, sigma, _) in enumerate(visits)]
    for mode in MODES:
        gates = list(windows(mode, visits))
        blank = blanks.get(mode, blanks["full"])
        ys = [v[mode] for v, _, _ in draws]
        acquired = np.stack([at_order(ys[0], *gates[0], order)[0]["early"]
                             for order in ORDERS], axis=1)
        chosen = choose(acquired)
        angular = chosen != 0
        joint = angular.copy()
        diagnostics = {}
        n_correct = np.zeros(NTRIAL, int)
        retained = available = 0
        for j, (y, (w, cut)) in enumerate(zip(ys, gates, strict=True)):
            truth, phi = at_order(y, w, cut, m)
            for field in ("early", "angles", "labels", "passed"):
                diagnostics[BURSTS[j] + "_" + field] = truth[field]
            if mode in READABLE:
                good, n, length = oracle(y, w, cut, m, phi, *draws[j][1:])
                n_correct += good
                retained += n
                available += length
            for order in np.unique(chosen[chosen != 0]):
                idx = np.flatnonzero(chosen == order)
                if order == m:
                    angular[idx] &= truth["angles"][idx]
                    joint[idx] &= truth["passed"][idx]
                else:
                    r = at_order(y[idx], w, cut, order)[0]
                    angular[idx] &= r["angles"]
                    joint[idx] &= r["passed"]
        # Reversal can only veto an accepted forward order.
        reverse = joint.copy()
        for y, (w, _) in zip(ys, gates, strict=True):
            for order in np.unique(chosen[reverse]):
                idx = np.flatnonzero(reverse & (chosen == order))
                v = w[::-1]
                reverse[idx] &= at_order(y[idx, :, ::-1], v, split(v), order)[0]["passed"]
        veto = reverse | (joint & blank[np.maximum(0, chosen-2)])
        accepted = joint & ~veto
        for i in range(NTRIAL):
            yield dict(m=m, mode=mode, trial=i, chosen=chosen[i],
                       angular=angular[i], joint=joint[i], veto=veto[i],
                       accepted=accepted[i], exact=accepted[i] and chosen[i] == m,
                       correct=n_correct[i] if available else None,
                       retained=retained or None, available=available or None,
                       **{k: v[i] for k, v in diagnostics.items()})


def summarize(rows):
    for m in (2, 4, 8):
        for mode in MODES:
            seq = [r for r in rows if r["mode"] == mode and r["m"] == m]
            assert len(seq) == NTRIAL
            fields = ["angular", "joint", "veto", "accepted", "exact"]
            fields += [name + "_" + field for name in BURSTS for field in ("early", "angles", "labels", "passed")]
            counts = {key: sum(bool(r[key]) for r in seq) for key in fields}
            yes = mode in READABLE
            def accuracy(den):
                return float(np.median([r["correct"]/r[den] for r in seq])) if yes else None
            yield dict(m=m, mode=mode, n=len(seq), selected=sum(int(r["chosen"] == m) for r in seq),
                       **counts, retained_accuracy=accuracy("retained"), all_accuracy=accuracy("available"))


def run(write=False):
    check()
    cuts = selection()
    visits = [(b, x, off, *weights(x, off), cuts[b]["cut"]) for b, x, off in data()]
    detail, sky, blanks = observed(visits)
    save("observed", sky, write)
    save("angles", detail, write)
    results = [row for m in (2, 4, 8) for row in replay(m, visits, blanks)]
    save("trials", results, write)
    save("summary", list(summarize(results)), write)
    if write:
        print((HERE / "observed.csv").read_text())
        print((HERE / "summary.csv").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="Write missing tables without overwriting.")
    run(parser.parse_args().create)
