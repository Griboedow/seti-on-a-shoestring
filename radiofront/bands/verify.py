"""Cross-check model projections, timing pair identities and per-source statistics."""

from math import comb

import numpy as np
import pandas as pd

from reduce import HERE, PITCHES, fit


def verify():
    rng = np.random.default_rng(8157)
    freq = np.linspace(1160, 1390, 19)
    x = np.stack(
        (
            np.zeros(len(freq)),
            freq,
            rng.normal(size=len(freq)),
            rng.uniform(0.3, 1, len(freq)),
        ),
        axis=1,
    )
    baseline = fit(x)
    for k, j in [(0, 1), (-1, 3)]:
        phi = 1.97
        # Independently refit all pitches on an explicit positive delay.
        y = x.copy()
        y[:, 2] += 2 * (1 + np.cos(2 * np.pi * freq / PITCHES[k] + phi))
        expected = baseline[..., 0] + 2 * (
            baseline[..., j] * np.cos(phi) - baseline[..., j + 1] * np.sin(phi)
        )
        np.testing.assert_allclose(fit(y)[..., 0], expected, atol=1e-10)
    visits = pd.read_csv(HERE / "visits.csv")
    scores = pd.read_csv(HERE / "scores.csv").set_index("system")
    details = pd.read_csv(HERE / "changes.csv")
    with np.load(HERE / "fits.npz") as data:
        assert len(data.files) == len(scores) == 49
        for key in data.files:
            q = scores.loc[key]
            t = visits[visits.system == key].mjd.to_numpy()
            assert np.all(np.diff(t) > 0) and np.all(t[1::2] - t[::2] >= 7)
            a = data[key]
            assert a.shape == (len(t), 2, 4, 2, 5)
            for k, j in [(0, 1), (-1, 3)]:
                diff = a[:, :, k, :, j : j + 2] - np.eye(2)
                assert abs(diff).max() < 1e-10
            xy = np.diff(a[..., 0], axis=0)[::2]
            phase = np.angle(xy[..., 0] + 1j * xy[..., 1])
            cosines = np.cos(phase[:, 0] - phase[:, 1])
            columns = ["primary", "div12", "div20", "mhz100"]
            expected = details.loc[details.system == key, columns].values
            np.testing.assert_allclose(cosines, expected, atol=1e-9)
            n, k = len(xy), np.sum(cosines[:, 0] > 0)
            p = sum(comb(n, j) for j in range(k, n + 1)) / 2**n
            np.testing.assert_allclose(p, q.p, rtol=1e-8)
            assert k == q.positive and n == q.pairs
    assert scores.p.min() > 0.01 / len(scores)
    counts = pd.read_csv(HERE / "recovery.csv", index_col=0)
    assert list(counts.sum()) == [51, 116, 0, 438, 0, 533]
    print("Checked the linear replay and 1,981 changes on 49 systems.")


if __name__ == "__main__":
    verify()
