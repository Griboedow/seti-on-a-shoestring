"""Verify the stored optical measurements, controls and optional FITS replay."""
import argparse
import json

from extract import DELTA, HERE, SOURCES, TAU, check, extract, np
from study import summarize


def load(name):
    return json.loads((HERE / name).read_bytes())


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            same(a[key], b[key])
    elif isinstance(a, list) or isinstance(a, float):
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-9)
    else:
        assert a == b


def examples():
    rng = np.random.default_rng(76332)
    index = np.arange(4)
    n = 1000
    phase = rng.uniform(-np.pi, np.pi, (n, 4))
    drive = rng.normal(size=(n, 4))
    offset = rng.uniform(0., TAU, n)
    d = rng.choice([-1, 1], n)*DELTA
    for k in range(3):
        phase[:, k+1] = -2*(phase[:, k]+d*(k == 1))+offset+drive[:, k+1]
    for a in (phase, drive):
        a += rng.normal(size=(n, 1))+index*rng.normal(size=(n, 1))
    expected = phase @ [2, -3, 0, 1]-drive @ [0, 1, -2, 1]
    np.testing.assert_allclose(expected, 4*d, atol=1e-12)
    # A pure displacement of the profile at slot 2 gives the very same answer.
    clock = rng.normal(size=(n, 1))+index*rng.normal(size=(n, 1))
    clock[:, 2] += 2*d/3
    np.testing.assert_allclose(-2*np.diff(clock, n=3).ravel(), 4*d, atol=1e-12)


def audit_panel(z, se, common, strong, result):
    # Rebuild support by checking each packet against its two neighbors.
    n = len(z)//4
    good = np.isfinite(z).all(axis=(1, 2))
    if strong:
        good &= (se <= 1/3).all(axis=(1, 2))
    full = {i for i in range(n) if all(good[4*i:4*i+4])}
    keep = sorted(i for i in full if i-1 in full or i+1 in full)
    assert (len(full), len(keep), n) == (result["complete"], result["used"], result["scheduled"])
    assert result["supported"] == (len(keep) >= 32)
    if not keep:
        return
    swap = []
    for i in keep:
        j = i+1
        if j not in full:
            j = i
            while j-1 in full:
                j -= 1
        swap.append(keep.index(j))
    assert sorted(swap) == list(range(len(keep)))
    rows = 4*np.array(keep)[:, None]+np.arange(4)
    # Use unit phasor products rather than differencing atan2 values.
    unit = z[rows]/abs(z[rows])
    a, b = unit[..., 0], unit[..., 1]
    r = a[:, 0]**2*a[:, 1].conj()**3*a[:, 3]
    refs = dict(third=b[:, 1]*b[:, 2].conj()**2*b[:, 3],
                clock=(a[:, 1]*a[:, 2].conj()**2*a[:, 3])**3,
                ideal=np.ones_like(r))
    signs = np.array([1., -1.])[:, None, None]
    for method, h in refs.items():
        statistic = r*h.conj()
        if method != "ideal":
            matched = statistic.real.mean(axis=0)
            moved = (r*h[swap].conj()).real.mean(axis=0)
            np.testing.assert_allclose(matched-moved, result[method]["timing_gain"], atol=1e-11)
            np.testing.assert_allclose((statistic**2).real.mean(axis=0).min(), result[method]["cos2"])
            np.testing.assert_allclose(abs((statistic**4).real.mean(axis=0)).max(), result[method]["cos4"])
            np.testing.assert_allclose(np.mean((statistic[:, 0].imag >= 0) ==
                                               (statistic[:, 1].imag >= 0)), result[method]["sign_agreement"])
        for size, delta in (("weak", DELTA), ("large", 2*DELTA)):
            projected = statistic[None]*np.exp(4j*signs*delta)
            assert_hits(projected, signs, result[size][method], n)
        if method in ("third", "clock"):
            pos, order = (1, 3) if method == "third" else (0, 1)
            baseline = z[rows[:, 2], :, pos]
            addition = common[rows[:, 2], pos][None, :, None]*(np.exp(2j*order*DELTA*signs/3)-1)
            change = 1+addition/baseline[None]
            perturbed = statistic[None]*(change/abs(change))**(6//order)
            assert_hits(perturbed, signs, result["weak"]["waveform_"+method], n)


def assert_hits(phasor, sign, rec, n):
    hits = np.all((phasor.imag >= 0) == (sign > 0), axis=-1)
    assert hits.sum() == rec["both_correct"]
    np.testing.assert_allclose([hits.mean(), hits.sum()/(2*n)], [rec["joint"], rec["scheduled"]])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Refit all epochs from cached FITS.")
    parser.add_argument("--fetch", action="store_true", help="Download missing FITS and refit.")
    args = parser.parse_args()
    for name in ("plan.json", "method.json", "forecast.json", "results_lock.json"):
        check(name)
    examples()
    prior = {}
    for stage in "ABC":
        meta = load(stage+"_sources.json")
        for source, row in meta.items():
            assert row["start"] > prior.get(source, -np.inf)
            prior[source] = row["stop"]
        report = load(stage+"_results.json")
        with np.load(HERE / (stage+"_fits.npz"), allow_pickle=False) as archive:
            same(report, summarize(archive))
            for label, item in report.items():
                z, se, common = (archive[label+"_"+k] for k in ("z", "se", "common"))
                for panel in ("all", "strong"):
                    audit_panel(z, se, common, panel == "strong", item[panel])
            if args.raw or args.fetch:
                fresh, arrays = extract(stage, fetch=args.fetch, audit=True)
                same(meta, fresh)
                assert set(archive) == set(arrays)
                for key in archive:
                    np.testing.assert_allclose(archive[key], arrays[key], atol=1e-7,
                                               rtol=2e-8, equal_nan=True)
        for source in SOURCES:
            r = report[source+"_SAP"]["all"]
            assert (r.get("candidate") is False) if r["supported"] else r.get("candidate") is None
            assert (r.get("weak", {}).get("useful") is False) if r["supported"] else True
        print(stage, "verified with raw flux-level shifts" if args.raw or args.fetch else "verified offline")


if __name__ == "__main__":
    main()
