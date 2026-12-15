"""Search an entire native panel for additive and reflected chirp copies."""

import numpy as np
import pandas as pd
from scipy.ndimage import correlate1d
from scipy.signal import find_peaks

from fetch import ROOT, SCR, metadata, panel

TRACKS = pd.read_csv(ROOT.parent / "ridges" / "tracks.csv")
RNG = np.random.default_rng(375017)


def robust(z, axis=None):
    m = np.median(z, axis=axis, keepdims=True)
    s = 1.4826 * np.median(abs(z - m), axis=axis, keepdims=True)
    return (z - m) / np.maximum(s, 1e-10)


def whiten(x, block=1024):
    """Suppress broadband or slowly varying power separately in each time row."""
    out = np.empty_like(x, dtype="f4")
    for j, row in enumerate(x):
        y = row.reshape(-1, block).astype("f8")
        y = robust(y, axis=1).clip(-5, 12)
        out[j] = (y - y.mean(axis=1, keepdims=True)).ravel()
    return out


def project(power, centers, sigma):
    """Integrated signal versus integer offset from a time-dependent center."""
    c = np.rint(centers).astype(int)
    width = int(np.ceil(4 * np.max(sigma)))
    ix = np.arange(-width, width + 1)
    weights = np.exp(-0.5 * ((ix[None, :] - (centers - c)[:, None]) / sigma) ** 2)
    weights /= np.linalg.norm(weights, axis=1, keepdims=True)
    shifts = np.arange(width - min(c), power.shape[1] - width - max(c))
    out = np.zeros(len(shifts), dtype=np.float64)
    for row, k, w in zip(power, c, weights):
        out += correlate1d(row, w, mode="constant")[shifts + k]
    return shifts, robust(out)


def evaluate(name, broad=False):
    records = [r for r in metadata() if r["candidate"] == name]
    anchor = TRACKS[TRACKS.candidate == name].iloc[0].center_MHz * 1e6
    cols = []
    paths = []
    reverse = []
    for rec in records:
        f, p, h = panel(rec)
        assert not h["downloaded_bytes"]
        dz = f[1] - f[0]
        q = TRACKS[(TRACKS.candidate == name) & (TRACKS.scan == rec["scan"])].iloc[0]
        v = q.slope
        obs = q.center_MHz * 1e6 + q.offset + v * (np.arange(16) - 7.5) * q["dt"]
        # The visibly wider MLc1 ridge calls for a moderately broader kernel.
        sigma = np.hypot(0.85, abs(v) * q["dt"] / dz / np.sqrt(12)) * (
            1.55 if name == "mlc1" else 1
        )
        if broad:
            shape = pd.read_csv(ROOT / "profiles.csv")
            a = shape[(shape.candidate == name) & (shape.scan == rec["scan"])].iloc[0]
            obs = (
                q.center_MHz * 1e6
                + a.offset_hz
                + a.slope * (np.arange(16) - 7.5) * q["dt"]
            )
            sigma = np.hypot(a.sigma_hz, a.slope * q["dt"] / np.sqrt(12)) / dz
        w = whiten(p)
        k0 = round((anchor - f[0]) / dz)
        assert abs(f[k0] - anchor) < 0.01
        for sign, series in [(1, paths), (-1, reverse)]:
            center = k0 + sign * (obs - anchor) / dz
            indx, scores = project(w, center, sigma)
            full = np.full(len(f), np.nan, dtype="f4")
            valid = (k0 + indx >= 0) & (k0 + indx < len(full))
            full[k0 + indx[valid]] = scores[valid]
            series.append(full)
        cols.append(paths[-1][k0])
    rows = []
    strongest = []
    for sense, array in [("same", np.stack(paths)), ("mirror", np.stack(reverse))]:
        common = np.all(np.isfinite(array), axis=0)
        # Exclude a 12 kHz radius around the published snippet center in both families.
        common &= abs(f - anchor) > 12000
        band = array[:, common]
        shift = f[common] - anchor
        floor = band.min(axis=0)
        peaks = find_peaks(floor, distance=40)[0]
        top = peaks[np.argsort(-floor[peaks])[:15]]
        for j, k in enumerate(top):
            strongest.append(
                {
                    "candidate": name,
                    "model": sense,
                    "rank": j + 1,
                    "translation_hz": shift[k],
                    "first": band[0, k],
                    "second": band[1, k],
                    "third": band[2, k],
                    "minimum": floor[k],
                }
            )
        # Random circular shifts preserve the per-scan correlation structure.
        # These are controls for alignment in frequency, conditional on this template.
        # Threshold masks make large ensembles inexpensive.
        select = band[0] >= floor[top[0]]
        ix = np.flatnonzero(select)
        counters = 0
        for _ in range(20):
            offs = RNG.integers(0, len(floor), size=(2, 100, 1))
            good = band[1, (ix[None, :] + offs[0]) % len(floor)] >= floor[top[0]]
            good &= band[2, (ix[None, :] + offs[1]) % len(floor)] >= floor[top[0]]
            counters += np.any(good, axis=1).sum()
        rows.append(
            {
                "candidate": name,
                "model": sense,
                "n_shifts": len(floor),
                "min_target_score": min(cols),
                "best_other_min": floor[top[0]],
                "n_alignment_controls": 2000,
                "n_control_as_high": counters,
                "n_min_over_4": int(np.sum(floor > 4)),
                "n_min_over_5": int(np.sum(floor > 5)),
            }
        )
        if not broad:
            np.savez_compressed(
                SCR / f"{name}_{sense}.npz", freq_hz=f, scores=array, anchor=anchor
            )
    return rows, strongest


def main():
    rows = []
    strongest = []
    for candidate in ["mlc1", "mlc2"]:
        r, s = evaluate(candidate)
        rows += r
        strongest += s
        print(pd.DataFrame(r).to_string(index=False), flush=True)
        print(
            pd.DataFrame(s).query("rank<=4").round(2).to_string(index=False), flush=True
        )
    pd.DataFrame(rows).to_csv(ROOT / "copies.csv", index=False, float_format="%.6f")
    pd.DataFrame(strongest).to_csv(
        ROOT / "copy_peaks.csv", index=False, float_format="%.6f"
    )


if __name__ == "__main__":
    main()
