"""Measure signed broad-line scores using a Fourier-domain Gaussian filter."""

from pathlib import Path

import numpy as np
from scipy.fft import irfft, rfft

from predict import DT, NATIVE, REL_TIME, SIGMA, STEP, TOP, F, V

STRIDE = 4
EDGE = int(np.ceil(4000 / STEP))
FAMILIES = ("same", "opposite", "scaled")


def whiten(raw):
    """Standardize each time and frequency segment without using a candidate."""
    shape = raw.shape
    x = raw.astype("f4", copy=True).reshape(-1, 4096)
    x -= np.median(x, axis=1, keepdims=True)
    s = 1.4826 * np.median(abs(x), axis=1, keepdims=True)
    if np.any(s <= 0):
        raise ValueError("Nonpositive median absolute deviation")
    x /= s
    np.clip(x, -5, 8, out=x)
    x -= x.mean(axis=1, keepdims=True)
    return x.reshape(shape)


def frequency(block, index):
    return TOP - ((block + 1) * NATIVE - 1 - index) * STEP


def coefficient(block, family):
    if family == "scaled":
        return frequency(block, (NATIVE - 1) / 2) / F[0]
    return {"same": 1.0, "opposite": -1.0}[family]


def family_path(block, family, visit):
    a = coefficient(block, family)
    j = visit - 1
    return (
        a * (F[j] - F[0] + V[j] * REL_TIME) / STEP,
        np.hypot(abs(a) * SIGMA[j], a * V[j] * DT / np.sqrt(12)) / STEP,
    )


def fixed_path(row):
    x = (row.mid_hz - frequency(row.block, 0)) / STEP
    k = round(x)
    sigma = 5.0 if row.kind == "known" else row.sigma_hz
    return (
        k,
        x - k + row.rate_hz_s * REL_TIME / STEP,
        np.hypot(sigma, row.rate_hz_s * DT / np.sqrt(12)) / STEP,
    )


def convolve(spectra, offsets, widths, sep=6):
    """Return all shifted contrasts. Mask edges before scientific use.

    For y_j(x) = sum[G_w(x+d_j-u) I_j(u)], a positive frequency
    displacement d_j is a *positive* phase ramp in the inverse FFT.
    """
    n = 2 * (spectra.shape[-1] - 1)
    w = np.broadcast_to(np.asarray(widths, dtype="f8"), len(offsets))
    out = np.empty((len(offsets), n), dtype=spectra.real.dtype)
    angular = np.arange(n // 2 + 1) * (2 * np.pi / n)
    for i, (delta, sig) in enumerate(zip(offsets, w)):
        k = min(len(angular), int(np.ceil(n * 1.35 / sig)) + 1)
        coord = angular[:k]
        kernel = np.exp(-0.5 * (coord * sig) ** 2)
        if sep:
            kernel *= 1 - np.cos(sep * coord * sig)
        shifted = np.zeros(n // 2 + 1, dtype=spectra.dtype)
        shifted[:k] = spectra[i, :k] * (kernel * np.exp(1j * coord * delta))
        out[i] = irfft(shifted, n=n, overwrite_x=True)
    return out


def scores(spectra, offsets, width):
    arr = convolve(spectra, offsets, width)
    margin = int(np.ceil(np.max(abs(offsets)) + 10 * width + 2))
    n = arr.shape[1]
    core = slice(margin, n - margin)
    total = arr.sum(axis=0, dtype="f8")
    center = np.median(total[core])
    scale = 1.4826 * np.median(abs(total[core] - center))
    assert scale > 0 and margin < n // 2
    z = ((total - center) / scale).astype("f4")
    z[:margin] = np.nan
    z[-margin:] = np.nan
    return {
        "z": z,
        "pos": (arr > 0).sum(axis=0).astype("u1"),
        "center": center,
        "scale": scale,
    }


def project(raw, block, visit, forecast, folder):
    """Cache per-visit score arrays independently. No cross-visit choice here."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    spectra = rfft(whiten(raw), axis=1)
    for family in FAMILIES:
        offset, width = family_path(block, family, visit)
        v = scores(spectra, offset, width)
        assert np.isfinite(v["z"][EDGE:-EDGE]).all()
        np.savez(folder / f"{block}_{family}_{visit}.npz", **v)
    for row in forecast[
        (forecast.block == block) & (forecast.visit == visit)
    ].itertuples():
        k, offset, width = fixed_path(row)
        v = scores(spectra, offset, width)
        delta = np.arange(-int(500000 / STEP), int(500000 / STEP) + 1)
        inside = (k + delta >= 0) & (k + delta < NATIVE)
        use = delta[inside]
        z = np.full(len(delta), np.nan, dtype="f4")
        z[inside] = v["z"][k + use]
        assert np.isfinite(z[len(delta) // 2])
        np.savez(
            folder / f"{row.name}_{visit}.npz",
            z=z,
            pos=v["pos"][k],
            center=v["center"],
            scale=v["scale"],
        )


def check_fft():
    rng = np.random.default_rng(772)
    noise = rng.normal(size=(16, 4096))
    shift = np.linspace(-70.2, 75.2, 16)
    widths = np.linspace(2.2, 22, 16)
    actual = convolve(rfft(noise), shift, widths)
    # Independent direct finite-grid quadrature of the same filter.
    for i, (delta, w) in enumerate(zip(shift, widths)):
        dx = (np.arange(4096) - 2065 - delta) / w
        kernel = np.exp(-0.5 * dx**2) - 0.5 * (
            np.exp(-0.5 * (dx + 6) ** 2) + np.exp(-0.5 * (dx - 6) ** 2)
        )
        ref = noise[i] @ kernel / (np.sqrt(2 * np.pi) * w)
        assert abs(actual[i, 2065] - ref) < 2e-10
    print("Direct quadrature and Fourier projection agree.")


if __name__ == "__main__":
    check_fft()
