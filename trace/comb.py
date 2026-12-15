"""Retrospective test of 1 kHz periodicity after masking the target and catalog hits."""

import argparse
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.fft import rfft
from scipy.interpolate import CubicHermiteSpline

from comparison import MARK, B, panels
from local import WIDTH, interpolate
from matched import convolve, frequency, whiten
from original import original_on
from predict import CAD, DT, MID, NATIVE, REL_TIME, ROOT, SIGMA, STEP, hits
from retrieve import BLOCKS, raw, verify_freeze

HALF = NATIVE // 2
HARM = np.arange(1, 11)
SPACING = 1_000.0
GRID = np.linspace(-2, 2, 4001)
CONTROLS = np.r_[np.arange(-130, -2), np.arange(3, 131)]
ANCHORS = pd.read_csv(ROOT / "anchors.csv")


@lru_cache(maxsize=1)
def basis():
    return np.exp(
        -2j * np.pi * STEP * np.arange(HALF)[:, None] * HARM[None, :] / SPACING
    ).astype("c8")


def clock_motion(scan, hitscan):
    estimates = {}
    t = CAD.start_seconds.iloc[scan] + 8 * DT
    for family, q in ANCHORS.groupby("family"):
        fit = CubicHermiteSpline(MID, q.mid_hz.to_numpy(), q.rate_hz_s.to_numpy())
        expected = float(fit(t))
        j = np.argmin(abs(hitscan.mid.to_numpy() - expected))
        ref = hitscan.iloc[j]
        assert abs(ref.mid - expected) < 3
        estimates[family] = ref.drift / ref.mid
    return estimates


def clean_mask(block, hitscan):
    start = frequency(block, 0)
    end = frequency(block, NATIVE - 1)
    f = start + STEP * np.arange(NATIVE)
    keep = abs(f - CAD.mid_MHz.iloc[0] * 1.0e6) > 12000
    lines = hitscan.mid.to_numpy()
    for mid in lines[(lines >= start - 1000) & (lines <= end + 1000)]:
        lo, hi = np.searchsorted(f, [mid - 1000, mid + 1000])
        keep[lo:hi] = False
    return keep


def intensity(coeff, velocities, unit=SPACING):
    # Rows are times and columns are harmonics. The absolute phase of each
    # harmonic is unknown and marginalized here by summing squared amplitudes.
    t = REL_TIME[None, :, None] * HARM[None, None, :]
    phase = np.exp(2j * np.pi * np.atleast_1d(velocities)[:, None, None] * t / unit)
    return (abs((phase * coeff[None, :, :]).sum(axis=1)) ** 2).sum(axis=1) / 16


def period_controls(x, n):
    # Each control fundamental is exactly on a Fourier bin. Except for this
    # discretization, treat the observed period and controls in the same way.
    channels = round(HALF * STEP / SPACING) + CONTROLS
    coeff = rfft(x, axis=1)[:, channels[:, None] * HARM].transpose(1, 0, 2) / np.sqrt(n)
    out = np.zeros((len(channels), 201))
    grid = np.linspace(-2.0, 2.0, 201)
    # Work in cycles per second so that the sinusoid uses the actual spacing.
    for j, (idx, y) in enumerate(zip(channels, coeff)):
        out[j] = intensity(y, grid, unit=HALF * STEP / idx)
    return out, grid


def residual(coeff, velocities, width):
    """Residual timing-coherence energy and template loss after clock projection."""
    refs = np.array([velocities[g] for g in ("static", "A", "B", "C")])
    energies = []
    use = []
    for h, col in zip(HARM, coeff.T):
        fac = -2j * np.pi * h * REL_TIME / SPACING
        basis = np.exp(fac[:, None] * refs[None, :])
        u, s, _ = np.linalg.svd(basis, full_matrices=False)
        q = u[:, s > s[0] * 1e-4]
        trial = np.exp(fac * velocities["same"])
        rem = trial - q @ (q.conj().T @ trial)
        norm = np.linalg.norm(rem)
        if norm < 1e-8:
            continue
        energies.append(abs(rem.conj() @ col / norm) ** 2)
        use.append(norm**2 / 16)
    weights = np.exp(-((2 * np.pi * HARM * width / SPACING) ** 2))
    return sum(energies), np.average(use, weights=weights)


def measure(block, scan, power, table):
    x = whiten(power)
    mask = clean_mask(block, table)
    x[:, ~mask] = 0
    references = clock_motion(scan, table)
    fr, rate = interpolate(scan, "chord")
    vv = float(np.mean(rate))
    sig = WIDTH if scan % 2 else SIGMA[scan // 2]
    curves = []
    rows = []
    for half in (0, 1):
        region = slice(half * HALF, (half + 1) * HALF)
        data = x[:, region]
        n = mask[region].sum()
        if n < HALF // 3:
            # A dense catalog can mask most of a half-block. Keep the guard
            # and report an unmeasured row rather than shrinking the masks.
            rows.append(
                {
                    "block": block,
                    "scan": scan,
                    "half": half,
                    "n_channels": n,
                    "best_rate": np.nan,
                }
            )
            curves.append(None)
            continue
        coeff = data @ basis() / np.sqrt(n)
        energy = intensity(coeff, GRID)
        control, coarse = period_controls(data, n)
        fm = frequency(block, half * HALF + (HALF - 1) / 2)
        rates = dict(
            same=vv,
            opposite=-vv,
            scaled=vv * fm / np.mean(fr),
            static=0.0,
            **{k: fm * v for k, v in references.items()},
        )
        proposed = intensity(coeff, list(rates.values()))
        best = GRID[energy.argmax()]
        peak = energy.max()
        resid, efficiency = residual(coeff, rates, np.hypot(sig, DT * vv / np.sqrt(12)))
        rows.append(
            dict(
                block=block,
                scan=scan,
                half=half,
                n_channels=n,
                best_rate=best,
                peak=peak,
                total=np.sum(abs(coeff) ** 2),
                q99_neighbor_max=np.quantile(control.max(axis=1), 0.99),
                neighboring_max_ge=np.sum(control.max(axis=1) >= energy[::20].max()),
                residual_same=resid,
                residual_retention=efficiency,
                **{f"v_{label}": val for label, val in rates.items()},
                **{f"energy_{label}": e for label, e in zip(rates, proposed)},
            )
        )
        curves.append((energy, control))
    if any(x is None for x in curves):
        return rows, {"block": block, "scan": scan, "n_controls": 0}, []
    lo, hi = curves
    # First half sets the drift rate. Quantify transfer to the second half.
    k = np.argmax(lo[0][::20])
    z = np.minimum(lo[0][::20][k], hi[0][::20][k])
    kk = np.argmax(lo[1], axis=1)
    ix = np.arange(len(kk))
    placebo = np.minimum(lo[1][ix, kk], hi[1][ix, kk])
    cross = {
        "block": block,
        "scan": scan,
        "train_rate": coarse[k],
        "transferred": hi[0][::20][k],
        "test_over_peak": hi[0][::20][k] / hi[0].max(),
        "minimum": z,
        "neighbor_q99": np.quantile(placebo, 0.99),
        "neighbor_ge": np.sum(placebo >= z),
        "n_controls": len(kk),
    }
    detail = (
        [
            {"scan": scan, "rate": g, "lower": lo[0][j], "upper": hi[0][j]}
            for j, g in enumerate(GRID)
            if j % 10 == 0
        ]
        if block == B
        else []
    )
    return rows, cross, detail


def repeats(scan, power, tab):
    """Compare the MLc1 profile to corresponding positions 1 kHz apart."""
    f, v = interpolate(scan, "chord")
    sigma = WIDTH if scan % 2 else SIGMA[scan // 2]
    w = np.hypot(sigma, v * DT / np.sqrt(12)) / STEP
    delta = (f - frequency(B, MARK)) / STEP
    y = power.astype("f8")
    y = y / np.median(y, axis=1, keepdims=True) - 1
    contrast = convolve(rfft(y), delta, w, 6) * np.sqrt(2)
    idx = np.r_[np.arange(-240, -12), [0], np.arange(13, 241)]
    center = MARK + idx * SPACING / STEP
    k = np.floor(center).astype(int)
    a = center - k
    pooled = (1 - a) * contrast[:, k] + a * contrast[:, k + 1]
    near = tab.mid.to_numpy()
    bad = np.zeros(len(k), dtype=bool)
    for line in near[abs(near - f.mean()) < 250000]:
        bad |= abs(f.mean() + idx * SPACING - line) < 1500
    use = (idx != 0) & ~bad
    amps = pooled.mean(axis=0)
    level = amps[idx == 0][0]
    bg = np.median(amps[use])
    spread = 1.4826 * np.median(abs(amps[use] - bg))
    return {
        "scan": scan,
        "source": CAD.source.iloc[scan],
        "fractional_peak": level,
        "n_same_phase": int(use.sum()),
        "median_same_phase": bg,
        "mean_same_phase": np.mean(amps[use]),
        "mad_sigma": spread,
        "at_least_as_high": np.sum(amps[use] >= level),
        "offset_q95": np.quantile(amps[use], 0.95),
        "offset_max": np.max(amps[use]),
    }


def main(stage):
    atlas = hits()
    if stage == "remote":
        verify_freeze()
        stream = ((b, 2 * (j - 1), raw(b, j)[1]) for b in BLOCKS for j in (1, 2, 3))
    else:
        _, data = original_on()
        if stage == "local":
            data.update(panels())
        stream = ((B, j, data[j]) for j in sorted(data))
    table = []
    rows = []
    detail = []
    folds = []
    for b, j, p in stream:
        m, c, g = measure(b, j, p, atlas[j])
        table.extend(m)
        rows.append(c)
        detail.extend(g)
        if b == B:
            folds.append(repeats(j, p, atlas[j]))
        print(
            b,
            j,
            np.round([a["best_rate"] for a in m], 3),
            round(c.get("test_over_peak", np.nan), 3),
            c.get("neighbor_ge", np.nan),
            flush=True,
        )
    location = ROOT if stage != "pilot" else ROOT / "scratch"
    for label, out in [
        ("power", table),
        ("transfer", rows),
        ("curves", detail),
        ("fold", folds),
    ]:
        if out:
            pd.DataFrame(out).to_csv(
                location / f"comb_{stage}_{label}.csv", index=False, float_format="%.8f"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["pilot", "local", "remote"])
    main(parser.parse_args().stage)
