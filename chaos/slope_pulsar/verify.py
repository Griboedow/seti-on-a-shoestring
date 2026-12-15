"""Offline reproduction of every sky position, slope and replay. No web access."""
import argparse
import csv
import numpy as np
from scipy.fft import fft

from study import OUTPUTS, calculate
from archive import HERE, pin, FS, HEAD, WIDTH, N, WINDOW, STRIDE, CHANNEL, BLOCKS
import gate
from windows import STAGES, record, valid, badblocks, outline, BAND, TEST
from search import ORDERS, TAU, FFT, scan, groups
from replay import waves, rivals, agreement


def offsets():
    """Reconstruct absolute samples independently from each file and byte offset."""
    intervals = []
    for stage in STAGES:
        for spin, use, win in outline(stage):
            for start, error, jobs in win:
                assert abs(error) <= .5
                at = start
                for file, pos, size in jobs:
                    block, local = divmod(pos, STRIDE)
                    channel, inner = divmod(local-HEAD, WIDTH*N)
                    assert channel == CHANNEL and inner % WIDTH == size % WIDTH == 0
                    assert inner+size <= WIDTH*N
                    origin = (file*128+block)*N+inner//WIDTH
                    assert origin == at
                    at += size//WIDTH
                assert at == start+WINDOW and 0 <= start < at <= BLOCKS*N
                intervals.append((start, at))
    intervals.sort()
    assert len(intervals) == 384*3
    assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))
    assert len(set(TEST)) == 64 and np.isin(TEST, BAND).all()
    assert gate.ROWS*gate.DT <= 16*gate.PERIOD < (gate.ROWS+1)*gate.DT
    # A tone at a signed FFT frequency accumulates the *positive* start error.
    # Build locally to avoid numerical phase loss from billion-sample indices.
    _, _, windows = outline("A")[0]
    for k in (-5013, 1935):
        error = windows[0][1]
        t = np.arange(WINDOW)+error
        x = np.exp(2j*np.pi*k*t/WINDOW)
        value = np.fft.fft(x)[k]/WINDOW*np.exp(-2j*np.pi*k*error/WINDOW)
        np.testing.assert_allclose(value, 1, atol=1e-10)


def direct(data):
    """Check all moving projections via actual angles and explicit n-1 / 3n-2 phases."""
    ids = data["A"]["tested"]
    samples = groups(data, ids, "moving")
    r = scan(samples)
    for h, m in enumerate(ORDERS):
        start = 0
        for j, (d, good) in enumerate(samples):
            t = np.angle(d.astype(complex))
            n = start+np.arange(len(good))
            start += len(good)
            use1 = good[:-1] & good[1:]
            use2 = good[:-2] & good[1:-1] & good[2:]
            p = m*(2*t[:, :-1]-t[:, 1:])
            q = m*(4*t[:, :-2]-t[:, 2:])
            if j == 0:
                for i in range(0, len(t), 48):
                    v = np.exp(1j*p[i:i+48, :, 0])*use1
                    index = abs(fft(v, n=FFT, axis=1)).argmax(axis=1)
                    np.testing.assert_array_equal(index, r["peak"][i:i+48, h])
                w = TAU*r["peak"][:, h, None]/FFT
            a = np.exp(1j*(p-w[..., None]*(n[:-1]-1)[:, None]))[:, use1].mean(axis=1)
            b = np.exp(1j*(q-w[..., None]*(3*n[:-2]-2)[:, None]))[:, use2].mean(axis=1)
            if j == 0:
                phase = np.angle(a[:, 0])
                np.testing.assert_allclose(np.exp(1j*phase), np.exp(1j*r["phi"][:, h]), atol=1e-10)
            on = t[:, good, 0]
            mtheta = m*on-w*n[good]
            width = np.maximum.reduce([abs(np.exp(1j*k*mtheta).mean(axis=1)) for k in (1, 2, 4)])
            raw = np.maximum.reduce([abs(np.exp(1j*(on-(w+TAU*k)*n[good]/m)).mean(axis=1))
                                     for k in range(m)])
            vals = dict(a=(a[:, 0]*np.exp(-1j*phase)).real, b=(b[:, 0]*np.exp(-3j*phase)).real,
                        off_a=abs(a[:, 1]), off_b=abs(b[:, 1]), blank_a=abs(a[:, 2]),
                        blank_b=abs(b[:, 2]), width=width, raw=raw)
            for key, v in vals.items():
                np.testing.assert_allclose(v, r[key][:, j, h], atol=1e-10, rtol=1e-10)


def artificial():
    # The forecast identity survives whole-sector shifts and a missing spin,
    # including a discontinuity between the frozen sections.
    for m in (2, 4, 8):
        _, _, y, k, w = next(waves(m))
        n = np.arange(384)
        wrapped = np.exp(1j*m*y)
        d = wrapped[:, :-1]**2*wrapped[:, 1:].conj()
        e = wrapped[:, :-2]**4*wrapped[:, 2:].conj()
        np.testing.assert_allclose(e, d[:, :-1]**2*d[:, 1:], atol=1e-11)
        err = d*np.exp(-1j*TAU*w*(n[:-1]-1))
        np.testing.assert_allclose(err-err[:, :1], 0, atol=1e-10)
        # Shift each synthetic slope to an exact grid point for this identity.
        peak = np.rint(w*FFT)
        angle = y+(TAU/m)*(peak/FFT-w)*n
        x = np.exp(1j*angle[:4])
        parts = []
        for left, right in ((0, 192), (192, 288), (288, 384)):
            mask = np.ones(right-left, bool)
            mask[13] = False
            v = np.repeat(x[:, left:right, None], 3, axis=2)
            v[:, ~mask] = 0
            parts.append((v, mask))
        r = scan(parts)
        np.testing.assert_array_equal(r["peak"][:, m-2], (peak[:4, 0] % FFT).astype(int))
        for key in ("a", "b"):
            np.testing.assert_allclose(r[key][:, :, m-2], 1, atol=1e-10)
        assert not r["ok"][:, :, m-2].any()  # Identical on/off gates.
        right, count = agreement(parts, k[:4], m, r)
        np.testing.assert_array_equal(right, np.full(4, count))
    # Confirm the rival is never the modified bin, even for an original winner.
    trial = dict(score=np.array([.80, .75, .70]), pick=np.array([4, 3, 5]))
    scores, ids = rivals(trial, TEST[:3])
    assert ids[0] == TEST[1] and np.all(ids[1:] == TEST[0])
    assert scores[0] == .75 and np.all(scores[1:] == .80)


def check(raw=False):
    pin("results.json", OUTPUTS)
    badblocks(raw)
    offsets()
    artificial()
    data = {stage:record(stage) for stage in STAGES}
    direct(data)
    tables = calculate(raw)
    for key, table in tables.items():
        with (HERE/key).open() as fp:
            orig = list(csv.DictReader(fp))
        for row, expected in zip(table, orig, strict=True):
            assert list(row) == list(expected)
            for col, value in row.items():
                if isinstance(value, (float, np.floating)):
                    np.testing.assert_allclose(value, float(expected[col]), rtol=1e-9, atol=1e-10)
                else:
                    assert str(value) == expected[col], (key, col, value)
    trials = tables["sensitivity.csv"]
    assert len(trials) == 78
    for row in trials:
        assert row["trials"] == 64
        assert row["grid"] == row["exact"]+row["lost_lower"]+row["lost_other"]
        assert row["exact"]+row["harmonic"] <= row["passed"] <= row["acquired"] <= 64
        assert row["exact_correct"] <= row["correct"] <= row["labels"]
    print(len(data["A"]["tested"]), "positions, 15 orders, 78 sensitivity settings,",
          "cached bytes and profiles" if raw else "offline tables", "verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", action="store_true", help="also check all cached data ranges")
    check(p.parse_args().raw)
