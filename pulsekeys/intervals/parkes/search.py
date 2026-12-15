"""Replay the two prespecified frequency checks from the reduced Parkes samples."""

import json
from pathlib import Path

import numpy as np
from scipy.fft import rfft

HERE = Path(__file__).resolve().parent
CENTERS = {"J1643-4505": 4.21247, "J1644-4559": 2.19742}
OFFSETS = np.r_[0, -np.arange(1, 33), np.arange(1, 33)] * 0.008
GRID = np.arange(-30, 31) * 0.00005
H = np.arange(1, 17)
AMPS = (0.025, 0.05, 0.1, 0.2)


def grid(center, dt, size):
    freq = center + OFFSETS[:, None] + GRID
    indices = np.rint(freq[:, :, None] * H * dt * size).astype(int)
    return freq, indices


def fold(x, t, freq):
    phase = (freq * t % 1 * 64).astype(int)
    return np.bincount(phase, weights=x, minlength=64) / np.bincount(
        phase, minlength=64
    )


def inspect(y, dt, inject=True):
    size = 1 << (8 * len(y) - 1).bit_length()
    fft = rfft(y.astype(float), n=size)
    t = np.arange(len(y)) * dt
    report = {}
    for name, center in CENTERS.items():
        freq, indices = grid(center, dt, size)
        trial = fft[indices]
        power = np.abs(trial) ** 2
        scale = np.median(power[1:], axis=(0, 1)) / np.log(2)
        scores = (power / scale).sum(-1)
        best = scores.max(axis=1)
        selected = scores[0].argmax()
        f = float(freq[0, selected])
        profile = fold(y, t, f)
        rank = int(np.sum(best >= best[0]))
        peak = int(profile.argmax())
        half = len(y) // 2
        pieces = [fold(y[:half], t[:half], f), fold(y[half:], t[half:], f)]
        outcome = {
            "frequency_hz": f,
            "period_s": 1 / f,
            "score": float(best[0]),
            "rank": rank,
            "median_control": float(np.median(best[1:])),
            "max_control": float(max(best[1:])),
            "harmonic_powers": (power[0, selected] / scale).tolist(),
            "max_by_offset": best.tolist(),
            "profile": profile.tolist(),
            "peak_bin": peak,
            "half_peak_bins": [int(s.argmax()) for s in pieces],
            "half_correlation": float(np.corrcoef(*pieces)[0, 1]),
        }
        if inject:
            # One injected train at the midpoint of each control search.
            # Linearity of the FFT lets all amplitudes share the same realization.
            rng = np.random.default_rng(56866)
            counts = {str(a): 0 for a in AMPS}
            sigma = 0.008 / np.sqrt(8 * np.log(2))
            t_rms = y.std(dtype=float)
            for i, c in enumerate(center + OFFSETS[1:], 1):
                dt_to_peak = ((t * c + rng.random()) % 1 - 0.5) / c
                pulse = t_rms * np.exp(-0.5 * (dt_to_peak / sigma) ** 2)
                added = rfft(pulse, n=size)[indices[i]]
                threshold = np.delete(best[1:], i - 1).max()
                for a in AMPS:
                    new = np.abs(trial[i] + a * added) ** 2 / scale
                    counts[str(a)] += int(new.sum(-1).max() > threshold)
            outcome["recovered_of_64"] = counts
        report[name] = outcome
    return report


if __name__ == "__main__":
    with np.load(HERE / "intensity.npz") as data:
        results = inspect(data["y"], float(data["dt"]))
    for name, row in results.items():
        print(name, {k: v for k, v in row.items() if not isinstance(v, list)})
    (HERE / "results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )
