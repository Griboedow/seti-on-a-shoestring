"""Post-selection sensitivity at order 11 and a conditional disorder benchmark."""
import json
import sys
import numpy as np
from study import run_sky
from reduce import reduction, pin
from receiver import HERE, REPEATS, measured, replay, rivals, waveforms

FILES = ["audit.md", "audit.py", "outputs.json"]


def shuffled(g, r):
    # The cuts on power and marginal moments are invariant to a permutation.
    use = ((r["width"][:, 0] <= .25) & (r["raw"][:, 0] <= .40) & r["power"][:, 0])
    i, h = np.where(use)
    ph = np.angle(g.astype(complex))[i] * (h[:, None, None]+1)
    z = np.exp(1j*ph).transpose(2, 1, 0).copy()
    z2, z4, c = z**2, z**4, z.conj()
    def winners(p):
        a = (z2[p[:-1]]*c[p[1:]]).mean(axis=0)
        b = (z4[p[:-2]]*c[p[2:]]).mean(axis=0)
        da = abs(a[0])
        db = (b[0]*np.exp(-3j*np.angle(a[0]))).real
        ok = (da >= .35) & (da >= abs(a[1])+.15) & (db >= .18) & (db >= abs(b[1])+.15)
        # Sorted by bin, then by ascending order within each bin.
        _, ix = np.unique(i[ok], return_index=True)
        return len(ix), float(da[ok][ix].max(initial=0))
    n, score = winners(np.arange(32))
    assert n == (r["pick"] > 0).sum()
    np.testing.assert_allclose(score, r["score"].max(), atol=1e-12)
    rng = np.random.default_rng(411796)
    samples = [winners(rng.permutation(32)) for _ in range(256)]
    counts, freq = np.unique([q[0] for q in samples], return_counts=True)
    return dict(observed=n, strongest=score, trials=len(samples),
                any=sum(v > 0 for v, _ in samples),
                at_least_observed_score=sum(s >= score for _, s in samples),
                bin_count_histogram={str(x):int(y) for x, y in zip(counts, freq)})


def experiments(r, bins):
    rival = rivals(r, bins)
    backgrounds = measured()
    trials = [next(waveforms(11, j)) for j in range(REPEATS)]
    rows = []
    for amp in (8, 16, 32, 64):
        records = [replay(11, "double", amp, *args[2:], backgrounds, rival) for args in trials]
        rows.append(dict(amp=amp, **{k:sum(int(d[k]) for d in records) for k in records[0]}))
    return rows


def audit():
    pin("audit_plan.json", FILES)
    bins, fields = reduction()
    r, _, _ = run_sky(bins, fields)
    return dict(order11=experiments(r, bins), shuffled=shuffled(fields[:, 0], r))


if __name__ == "__main__":
    if sys.argv[1:] == ["--plan"]:
        pin("audit_plan.json", FILES, create=True)
    elif not sys.argv[1:]:
        data = audit()
        out = HERE/"audit.json"
        if not out.exists():
            out.write_bytes((json.dumps(data, indent=2)+"\n").encode())
        assert data == json.loads(out.read_text())
        print(data)
    else:
        raise SystemExit("usage: python audit.py [--plan]")
