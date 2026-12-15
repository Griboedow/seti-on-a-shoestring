"""Offline replay of both panels. Pass --cache for a full raw-data cross-check."""
import argparse

import numpy as np
import pandas as pd

from archive import PANEL, PORTS, ROOT, SETTINGS, pin, read, reduce, transitions
from test import FROZEN, FINISHED, analyze


def independent(features, targets, means=None):
    """Solve using a stacked least-squares system instead of covariance inversion."""
    centers = [x.mean(0) for x in features]
    scale = np.vstack([(x-m)/np.sqrt(2*(len(x)-1)) for x, m in zip(features, centers)])
    ridge = (scale**2).sum()*.1/scale.shape[1]
    matrix = np.vstack((scale, np.sqrt(ridge)*np.eye(scale.shape[1])))
    lo, hi = centers if means is None else means
    direction = np.linalg.pinv(matrix)@np.linalg.pinv(matrix).T@(hi-lo)
    boundary = .5*(lo+hi)@direction
    scores = []
    for sign, x in zip((-1, 1), targets):
        z = sign*(x@direction-boundary)
        scores.append((np.count_nonzero(z > 0)+.5*np.count_nonzero(z == 0))/len(z))
    return np.mean(scores)


def crosscheck(stage, scores):
    coverage = pd.read_csv(ROOT/(stage+"_coverage.csv"))
    assert len(coverage) == 6*len(PANEL[stage])
    assert coverage.kept.between(300, 500).all()
    assert ((coverage.step-1000).abs() < .1).all()
    assert (coverage.jitter < 3).all()
    with np.load(ROOT/(stage+".npz"), allow_pickle=False) as data:
        assert len(data.files) == len(coverage)
        for row in coverage.itertuples():
            x = data[f"f{row.khz}_{row.setting}_{row.column-1}"]
            assert x.shape == (row.kept, 2, 5, 4) and x.dtype == np.int16
        for row in scores.itertuples():
            def pair(col, port=1, window=3):
                blocks = [data[f"f{row.khz}_{level}_{col-1}"].astype(float) for level in SETTINGS]
                return [(b[:, port, window]-b[:, port, 1])/1000 for b in blocks]
            def extended(x):
                spread = np.sqrt(((x-x.mean(1, keepdims=True))**2).mean(1))
                variation = abs(x[:, 1:]-x[:, :-1]).sum(1)/3
                return np.column_stack((x, spread, variation, x.max(1), x.min(1)))
            cal, test = pair(1), pair(row.column)
            assert [len(x) for x in test] == [row.n4, row.n8]
            u = np.array([x.mean() for x in pair(1, 0, 2)])
            fixed = np.linalg.lstsq(u[:, None], np.stack([x.mean(0) for x in cal]), rcond=None)[0]
            np.testing.assert_allclose([row.early, row.linear, row.scaled], [
                independent(list(map(extended, cal)), list(map(extended, test))),
                independent(cal, test), independent(cal, test, u[:, None]*fixed)], atol=1e-10)
            guard = max(.5, row.monitor, row.raw_monitor, row.pre, row.late)
            passed = row.early >= max(.70, guard+.10)
            assert row.passed == passed
            assert row.beyond == (passed and row.early >= max(row.linear, row.scaled)+.05
                                  and row.projected >= .60)


def boxes(records):
    """Independently integrate selected raw samples by explicit box overlaps."""
    for stage, group in records.groupby("stage"):
        reduce(stage, check=True)
        with np.load(ROOT/(stage+".npz")) as data:
            # One calibration and two test settings at the passing frequency.
            if stage != "validation":
                continue
            for level in SETTINGS:
                pick = group[(group.khz == 43) & (group.setting == level)]
                x, y = [read(item) for item in pick.itertuples()]
                for j, channel in enumerate(x):
                    indices = transitions(channel)[0]
                    block = data[f"f43_{level}_{j}"]
                    for n in (0, len(indices)//2, len(indices)-1):
                        for port, samples in enumerate((channel, y[j])):
                            for w, start in enumerate((-24, -20, -8, 1, 10)):
                                for cycle in range(4):
                                    a = indices[n]+(start+cycle)*500/43
                                    b = a+500/43
                                    i = np.arange(int(a)-2, int(b)+3)
                                    lengths = np.maximum(0, np.minimum(i+.5, b)-np.maximum(i-.5, a))
                                    actual = lengths@samples[i]/lengths.sum()
                                    assert abs(actual-block[n, port, w, cycle]/1000) < .000501


def main(raw):
    pin("lock.json", FROZEN)
    pin("receipt.json", FINISHED)
    manifest = pd.read_csv(ROOT/"manifest.csv")
    assert manifest.bytes.sum() == 746793066
    assert len(manifest) == manifest.file.nunique() == manifest.sha256.nunique() == 52
    expected = {(stage, f, level, port) for stage, fs in PANEL.items() for f in fs
                for level in SETTINGS for port in PORTS}
    assert set(zip(manifest.stage, manifest.khz, manifest.setting, manifest.channel)) == expected
    for stage in PANEL:
        score, inject = analyze(stage, check=True)
        crosscheck(stage, score)
        zero = inject.loc[inject.rms_ratio == 0, ["shape", "signed"]]
        assert len(zero) == len(score) and (zero == .5).all().all()
        assert len(inject) == 5*len(score)
        good = score.groupby("khz").passed.all()
        assert good.index[good].tolist() == ([43] if stage == "validation" else [])
        assert not score.beyond.any()
        if stage == "validation":
            assert (score.n4+score.n8).sum() == 17947
            np.testing.assert_allclose(score[["pre", "early", "late", "monitor"]].mean(),
                                       [.872116, .858212, .762949, .509446], atol=1e-6)
            assert inject.loc[inject.rms_ratio == .5, "shape"].min() > .90
    if raw:
        boxes(manifest)
    print("Verified both panels, calibrations, controls, injections and decisions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true", help="also reread all local raw files")
    main(parser.parse_args().cache)
