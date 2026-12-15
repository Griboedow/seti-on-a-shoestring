"""Diagnostic pixel-correlation check for a broadband copy between receiver nodes."""

import numpy as np
import pandas as pd
from scipy.fft import irfft, next_fast_len, rfft

from comb import clean_mask
from matched import frequency, whiten
from modulation import response
from original import original_on
from predict import DT, NATIVE, NODE, REL_TIME, ROOT, SIGMA, STEP, F, V, hits
from retrieve import raw


def power_at(p, first, center, j):
    k = (center - first + V[j] * REL_TIME) / STEP
    sigma = np.hypot(SIGMA[j], V[j] * DT / np.sqrt(12)) / STEP
    local = p[:, max(0, round(k.mean()) - 4096) : min(NATIVE, round(k.mean()) + 4097)]
    a = p / np.median(local, axis=1, keepdims=True)
    return response(a, k, np.full(16, sigma))


def residual(x):
    # Isolate random row-to-row, channel-to-channel power fluctuations.
    z = np.diff(x, axis=1)
    z -= z.mean(axis=0, keepdims=True)
    return z


def correlation(x, y, mask):
    good = mask[1:] & mask[:-1]
    good[:300] = False
    good[-300:] = False
    a = residual(x)
    b = residual(y)
    a[:, ~good] = 0.0
    b[:, ~good] = 0.0
    aa = np.sum(a * a, dtype="f8")
    bb = np.sum(b * b, dtype="f8")
    ab = np.sum(a * b, dtype="f8")
    # Zero padding plus blank edge pixels avoids wrap for all tested lags.
    n = next_fast_len(a.shape[1])
    s = np.zeros(n // 2 + 1, dtype="c16")
    for xt, yt in zip(a, b):
        s += rfft(xt, n=n).conj() * rfft(yt, n=n)
    shifts = np.r_[np.arange(-256, -3), np.arange(4, 257)]
    vals = irfft(s, n=n) / np.sqrt(aa * bb)
    r = ab / np.sqrt(aa * bb)
    assert abs(r - vals[0]) < 1.0e-6
    controls = vals[shifts]
    # Inject 1% of the standardized source fluctuation, with matched rms.
    recovery = (r + 0.01) / np.sqrt(1 + 0.01**2 + 0.02 * r)
    return {
        "pairs": good.sum(),
        "corr": r,
        "shift_med": np.median(controls),
        "shift_sigma": np.std(controls),
        "min_shift": controls.min(),
        "max_shift": controls.max(),
        "injected_1pct": recovery,
    }, controls


def main():
    atlas = hits()[::2]
    _, old = original_on()
    rows = []
    for j in range(3):
        original = old[2 * j]
        x = whiten(original)
        x0 = frequency(248, 0)
        clean = clean_mask(248, atlas[j])
        target = power_at(original, x0, F[j], j)
        for k, b in enumerate((185, 121, 58), start=1):
            f, p, _ = raw(b, j + 1)
            offset = (x0 + k * NODE - f[0]) / STEP
            delta = round(offset)
            assert abs(offset - delta) < 1.0e-5
            l = max(0, -delta)
            h = min(NATIVE, NATIVE - delta)
            y = whiten(p)
            a = x[:, l:h]
            d = y[:, l + delta : h + delta]
            used = clean[l:h] & clean_mask(b, atlas[j])[l + delta : h + delta]
            fit, controls = correlation(a, d, used)
            moved = power_at(p, f[0], F[j] + k * NODE, j)
            rows.append(
                dict(
                    node=k,
                    visit=j + 1,
                    block=b,
                    overlap=h - l,
                    source_fraction=target.mean(),
                    translated_fraction=moved.mean(),
                    fraction_ratio=moved.mean() / target.mean(),
                    n_controls=len(controls),
                    **fit,
                )
            )
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "leakage.csv", index=False, float_format="%.9f")
    print(out.round(6).to_string(index=False))


if __name__ == "__main__":
    main()
