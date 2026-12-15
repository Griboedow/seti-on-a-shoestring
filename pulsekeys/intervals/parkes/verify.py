"""Replay the frozen comparison and check both sets of selected Fourier coefficients."""

import json

import numpy as np
from search import HERE, inspect


def verify():
    with np.load(HERE / "intensity.npz") as data:
        y, dt = data["y"].astype(float), float(data["dt"])
    metadata = json.loads((HERE / "reduction.json").read_text())
    assert (
        len(y)
        == metadata["samples"]
        == metadata["rows"] * 128 - metadata["max_delay_bins"]
    )
    assert np.isfinite(y).all() and np.max(np.abs(y)) <= 6
    assert dt == metadata["native_dt"] * metadata["rebin"]
    expected = json.loads((HERE / "results.json").read_text())
    actual = inspect(y, dt)
    assert expected.keys() == actual.keys()
    nfft = 2 ** int(np.ceil(np.log2(8 * len(y))))
    t = np.arange(len(y)) / nfft
    spec = np.fft.rfft(y, n=nfft)
    for name, row in expected.items():
        for key, value in row.items():
            if isinstance(value, dict):
                assert actual[name][key] == value
            else:
                np.testing.assert_allclose(
                    actual[name][key], value, rtol=1e-8, atol=1e-10
                )
        values = np.asarray(row["max_by_offset"])
        assert len(values) == 65 and int((values >= values[0]).sum()) == row["rank"]
        for harmonic in range(1, 17):
            j = round(harmonic * row["frequency_hz"] * dt * nfft)
            coef = np.sum(y * np.exp(-2j * np.pi * j * t))
            np.testing.assert_allclose(spec[j], coef, atol=1e-7, rtol=1e-8)
        print(name, "rank", row["rank"], "of 65, half peaks", row["half_peak_bins"])


if __name__ == "__main__":
    verify()
