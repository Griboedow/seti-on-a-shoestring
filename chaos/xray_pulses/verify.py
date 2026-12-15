"""Offline replay of the held-out search. Optional full re-folds from cached events."""
import argparse
import numpy as np
import pandas as pd
from archive import HERE, ORDER, FROZEN, pin, compare
import fold
import test_words as words
import audit

FINAL = ["audit_lock.json", "audit.csv", "audit_blocks.npz"]


def direct_score(h):
    # Independent implementation via squared lengths of orthogonal projections.
    peak = h[:, :, 2:6].sum(2)
    y = np.log((peak+.5)/(h.sum(2)-peak+.5))
    n = (len(h)-3)//4
    q = []
    for r in range(4):
        z = y[r:r+4*n].reshape(n, 4, 2)
        z = z-z.mean(axis=1, keepdims=True)
        a = (z[:, 0]+z[:, 3]-z[:, 1]-z[:, 2])/2
        q.append((a*a).sum(0)/(z*z).sum((0, 1)))
    r = np.argmax(np.array(q)[:, 0])
    return q[r][1], n


def check_stage(stage, sample, full):
    visits = pd.read_csv(HERE/(stage+"_manifest.csv"))
    assert visits.obsid.tolist() == sample.obsid.tolist()
    assert visits["size"].tolist() == sample.bytes.tolist()
    assert visits.sha256.str.fullmatch("[a-f0-9]{64}").all()
    table = pd.read_csv(HERE/(stage+"_blocks.csv"))
    counts = np.load(HERE/(stage+"_pulses.npz"))["pulses"]
    assert counts.shape == (table.spins.sum(), 2, 16) and counts.dtype == np.uint16
    assert np.array_equal(table.offset, table.spins.cumsum()-table.spins)
    scores = words.stage_frame(stage)
    compare(stage+"_scores", scores)
    for result in scores.itertuples():
        blocks = table[table.obsid == result.obsid]
        assert np.all(blocks.start.to_numpy()[1:] >= blocks.stop.to_numpy()[:-1])
        direct, correlations = [], []
        for b in blocks.itertuples():
            h = counts[b.offset:b.offset+b.spins].astype(float)
            assert h.sum() == b.counts
            rate = h.sum(0)
            z = 2*(abs(np.fft.rfft(rate)[:, 1:5])**2).sum(1)/rate.sum(1)
            share = rate[:, 2:6].sum(1)/rate.sum(1)
            np.testing.assert_allclose(z, [b.z_even, b.z_odd])
            np.testing.assert_allclose(share, [b.peak_even, b.peak_odd])
            assert b.usable == (0 < b.frequency_index < 120 and min(z) >= 50 and min(share) > .25)
            if b.usable:
                direct.append(direct_score(h))
                split = b.spins//2
                correlations.append(np.corrcoef(h[:split, 0].sum(0), h[split:, 1].sum(0))[0, 1])
        q, n = zip(*direct)
        assert sum(n) == result.words
        np.testing.assert_allclose(np.average(q, weights=n), result.odd)
        print(f"{result.obsid}  {result.spins:4} spins  Q {result.odd:.4f}  "
              f"minimum split-profile correlation {min(correlations):.3f}")
    if full:
        fold.fold(stage, check=True)


def checks(full=False, raw_audit=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    pin("selection.json", ORDER)
    pin("lock.json", FROZEN)
    pin("audit_lock.json", audit.INPUTS)
    pin("receipt.json", FINAL)
    listings = pd.read_csv(HERE/"listings.csv")
    kept = listings[listings.bytes >= 20_000_000].copy().reset_index(drop=True)
    assert kept.obsid.is_unique and kept.groupby("name").size().to_dict() == {"Cen_X-3": 4, "Her_X-1": 3}
    assert kept.mjd.is_monotonic_increasing
    kept["stage"] = kept.groupby("name").cumcount().map(dict(enumerate("ABCD")))
    compare("selection", kept)
    for stage in "ABCD":
        check_stage(stage, kept[kept.stage == stage], full)
    for name, result in words.validation().items():
        compare(name, result)
    with np.load(HERE/"audit_blocks.npz") as audit_inputs:
        assert set(audit_inputs) == set(kept[kept.stage != "A"].obsid.astype(str))
        compare("audit", audit.collect(audit_inputs))
    if raw_audit:
        audit.replay(check=True)
    print("Verified 7 NICER visits, 5 held out, 399 draws per null and visit, and the acquisition audit.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true", help="re-extract all cached event lists")
    parser.add_argument("--audit", action="store_true", help="repeat photon-level injections from cache")
    args = parser.parse_args()
    checks(args.cache, args.audit)

