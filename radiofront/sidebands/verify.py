"""Cross-check the displayed spectra, scalar scores, shifts and permutations."""

import re
import zlib
from math import sqrt
from statistics import median

import numpy as np
import pandas as pd
from scipy.special import jv

from extract import DIGEST, HERE, PDF, source
from search import inject, narrow, transfers


def verify_pdf(raw):
    # The PDF retains step vertices even when consecutive heights are equal.
    # Bypass Poppler, the SVG interpreter and the channel grid reconstruction.
    path = source(7442831, PDF, DIGEST)
    paired = np.isfinite(raw[:, :2, 0]).all(axis=1)
    paired[:6] = False
    found = set()
    errors = []
    page = 0
    steps = rb"25[0-9.]+\s[0-9.]+\sm\s(?:[0-9.]+\s[0-9.]+\sl\s){100,}"
    for stream in re.finditer(
        rb"\bstream\r?\n(.+?)endstream", path.read_bytes(), re.DOTALL
    ):
        data = zlib.decompress(stream[1])
        if not data.startswith(b"q Q q"):
            continue
        page += 1
        if not paired[page - 1]:
            continue
        for match in re.finditer(steps, data):
            pathtext = match[0].replace(b"m", b" ").replace(b"l", b" ")
            x, y = np.fromstring(pathtext, sep=" ").reshape(-1, 2).T
            if x[-1] > 700 or np.median(y) < 1200:
                continue
            band = int(np.median(y) < 2600)
            vector = raw[page - 1, band]
            stored = vector[np.isfinite(vector)]
            original = y[:-1][np.diff(x) < 0][::-1]
            residual = min(
                np.max(abs(stored - original[i : i + len(stored)]))
                for i in range(len(original) - len(stored) + 1)
            )
            assert residual < 0.05
            errors.append(residual)
            found.add((page, band))
    assert page == len(raw) == 408
    assert found == {(i + 1, b) for i in np.flatnonzero(paired) for b in (0, 1)}
    print("Independent PDF traces", len(found), "max absolute error", max(errors))


def one(x):
    y = list(x[np.isfinite(x)])
    if not y:
        return None
    n = len(y)
    outer = y[: n // 4] + y[-(n // 4) :]
    baseline = median(outer)
    noise = max(1.42, 1.4826 * median(abs(v - baseline) for v in outer))
    peak = max((i for i in range(n) if abs(2 * i + 1 - n) <= 14), key=y.__getitem__)
    if peak < 35 or peak + 35 >= n or y[peak] - baseline < 6 * noise:
        return None
    width = 1
    for direction in [-1, 1]:
        k = peak + direction
        while 0 <= k < n and y[k] >= 0.5 * (y[peak] + baseline):
            width += 1
            k += direction
    if width > 5:
        return None
    core = [max(0, t - baseline) for t in y[peak - 2 : peak + 3]]
    denominator = noise * sqrt(sum(t * t for t in core) + sum(core) ** 2 / 6)

    def evaluate(spacing):
        k = peak + spacing
        b = median(y[k - 6 : k - 3] + y[k + 4 : k + 7])
        return (
            sum(a * (t - b) for a, t in zip(core, y[k - 2 : k + 3], strict=True))
            / denominator
        )

    return {q: [evaluate(-q), evaluate(q)] for q in range(16, 30)}


def verify_scores(raw):
    table = pd.read_csv(HERE / "scores.csv").set_index("page")
    selected = []
    for page, row in enumerate(raw[6:], 7):
        a, b = one(row[0]), one(row[1])
        if not (a and b):
            continue
        q = max(range(16, 27), key=lambda q: min(a[q]))
        qv = round(q * 95169.463 / 84521.169)
        t = table.loc[page]
        assert q == t.q and qv == t.qv
        for name, value in [("low", a[q]), ("high", b[q]), ("gas", b[qv])]:
            np.testing.assert_allclose(
                value, [t[name + "_left"], t[name + "_right"]], rtol=1e-8
            )
        d = np.clip(min(b[q]), -4, 4) - np.clip(min(b[qv]), -4, 4)
        np.testing.assert_allclose(d, t.difference, atol=1e-8)
        selected.append(page)
    assert selected == table.index.tolist()
    print("Scalar selection and offsets", len(selected), "pairs")


def verify_injection():
    raw = np.full((2, 2, 128), np.nan)
    raw[:, :, :101] = 0.0
    raw[:, :, 50] = 100.0
    _, _, a = narrow(raw)
    q = np.array([16.0, 20.5])
    for beta in [0.4, 0.75, 1, 1.3]:
        z = inject(raw, a, q, beta)
        np.testing.assert_allclose(
            np.nansum(z, axis=2) / 100,
            (jv(0, beta) ** 2 + 2 * np.cumsum(jv(np.arange(1, 4), beta) ** 2))[
                [2, 2, 1, 1]
            ].reshape(2, 2),
        )
        np.testing.assert_allclose(z[1, :, 70:72], 50 * jv(1, beta) ** 2)
        np.testing.assert_allclose(z[1, :, 29:31], 50 * jv(1, beta) ** 2)
        assert np.all(np.isnan(z[:, :, 101:]))
    for n in (16, 20, 32, 89):
        assignment = transfers(n)
        assert np.all(np.sort(assignment) == np.arange(n))
        assert np.all(
            np.minimum(assignment // 16, n // 16 - 1)
            == np.minimum(np.arange(n) // 16, n // 16 - 1)
        )
    print("Bessel power, clipping and grouped permutation checks passed")


if __name__ == "__main__":
    data = np.load(HERE / "profiles.npz")["traces"].astype(float)
    verify_pdf(data)
    verify_scores(data)
    verify_injection()
