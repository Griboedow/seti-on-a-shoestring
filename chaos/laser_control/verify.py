"""Offline replay including an independent fit of every held-out sign decision."""
import argparse
import json
import numpy as np
import pandas as pd
from archive import ROOT, PILOT, pin, reduce
from receiver import FROZEN, report

RECEIPT = ["lock.json", "later.npz", "decisions.csv", "noise.csv", "repeats.csv", "scores.csv"]


def independent(f, mode, xy, delay, rows, est):
    # Rebuild just the requested horizon, solving augmented least squares by SVD.
    n = (150+f-1)//f
    quarter = {5: 5, 10: 3, 15: 2}[f]
    train = np.arange(80, 1940)
    t = np.concatenate((train, rows))
    past = t[:, None]-quarter-np.arange(n)
    assert past[len(train):].min() >= 2000 and (t[len(train):]+delay).max() < 6100

    def residual(features, target):
        x, y = features[:len(train)], target[:len(train)]
        z = (features-x.mean(0))/x.std(0)
        a = np.vstack((z[:len(train)], np.sqrt(.001*len(train))*np.eye(x.shape[1])))
        b = np.r_[y-y.mean(), np.zeros(x.shape[1])]
        return target-y.mean()-z@np.linalg.lstsq(a, b, rcond=None)[0]

    signal = residual(xy[past, 0], xy[t, 0])
    if mode == "drive":
        observed = residual(xy[past, 0], xy[t+delay, 0])
    else:
        observed = residual(xy[past].reshape(len(t), -1), xy[t+delay, 1])
    q, y = signal[train-80], observed[train-80]
    gain = (y@q)/(q@q)
    q, y = signal[len(train):], observed[len(train):]
    s = np.sign(y)*np.sign(gain)
    score = .5+.25*(np.mean(s[q > 0])-np.mean(s[q <= 0]))
    rms = np.sqrt(np.mean((y/gain-q)**2)+(.020/gain)**2+.010**2)
    if delay == est.delay_ms//10:
        np.testing.assert_allclose([score, gain, rms], [est.chosen, est.gain, est.chosen_equiv],
                                   rtol=1e-7, atol=1e-9)
    if delay == 0:
        np.testing.assert_allclose([score, rms], [est.initial, est.initial_equiv], rtol=1e-7)
    if delay == 60:
        np.testing.assert_allclose(score, est.late)


def check(full):
    if not __debug__:
        raise RuntimeError("Run without -O")
    pin("pilot.json", PILOT)
    pin("lock.json", FROZEN)
    pin("receipt.json", RECEIPT)
    manifest = json.loads((ROOT/"manifest.json").read_text())
    assert len({x["sha256"] for x in manifest["records"].values()}) == 9
    decisions = report(check=True)
    alignment = pd.read_csv(ROOT/"alignment.csv")
    scores = pd.read_csv(ROOT/"scores.csv")
    assert len(scores) == 18
    with np.load(ROOT/"drive.npz") as u, np.load(ROOT/"pilot.npz") as a, np.load(ROOT/"later.npz") as b:
        for f in (5, 10, 15):
            rows = alignment[alignment.hz == f]
            assert rows.arm.tolist() == ["B", "C"]
            i = np.arange(6100)
            for mode in ("chaos2", "periodic", "drive"):
                key = f"{f:02d}_"+("periodic" if mode == "periodic" else "chaos2")
                xy = np.column_stack((u[key], np.concatenate((a[key], b[key])))).astype(float)
                assert np.isfinite(xy).all() and xy.shape == (10000, 2)
                assert np.corrcoef(xy[:3900, 0], xy[6100:, 0])[0, 1] > .98
                previous = set()
                for r in rows.itertuples():
                    first = r.t_periodic if mode == "periodic" else r.t_chaos
                    test = np.arange(first, first+r.rows, dtype=int)
                    coverage = set(range(int(test[0])-40, int(test[-1])+61))
                    assert not (coverage & previous)
                    previous.update(coverage)
                    idx = test if mode != "periodic" else (test-r.offset) % len(i)
                    alt = (idx+r.offset) % len(i)
                    assert min(idx.min(), alt.min()) >= 2100 and max(idx.max(), alt.max()) < 6040
                    s = scores[(scores.hz == f) & (scores["mode"] == mode) & (scores.arm == r.arm)].iloc[0]
                    for lag in {0, 60, int(s.delay_ms//10)}:
                        independent(f, mode, xy, lag, test, s)
    if full:
        reduce("holdout", check=True)
    print(decisions[["hz", "delay_association", "advantage"]].to_string(index=False))
    print("Verified 3 paired operating points and", alignment.rows.sum(), "aligned held-out targets.")


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--cache", action="store_true", help="also verify the original 10 kSa/s records")
    check(args.parse_args().cache)

