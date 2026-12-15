"""Full-width, ON-only interpolations for the already inspected OFF windows."""

import sys

import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline
from scipy.special import ndtri
from scipy.stats import rankdata

from predict import CAD, DT, MID, REL_TIME, ROOT, SCR, SIGMA, STEP, F, V

sys.path.insert(0, str(ROOT.parent / "ridges"))
import read_archive

# Spectra ascend in frequency. The first stored bin is one channel above low_MHz.
FIRST = CAD.mid_MHz.iloc[0] * 1e6 - 2047 * STEP
WIDTH = float(np.median(SIGMA))
NTRIAL = 100_000


def spectra():
    if not (read_archive.SCR / "top_8_data.pkl").is_file():
        SCR.mkdir(exist_ok=True)
        read_archive.SCR = SCR
    return read_archive.read()[0]["mlc1"]


def interpolate(scan, model):
    t = CAD.start_seconds.iloc[scan] + (np.arange(16) + 0.5) * DT
    j = scan // 2
    if scan in (0, 2, 4):
        return F[j] + V[j] * REL_TIME, np.full(16, V[j])
    assert scan in (1, 3)
    if model == "chord":
        speed = (F[j + 1] - F[j]) / (MID[j + 1] - MID[j])
        return F[j] + speed * (t - MID[j]), np.full(16, speed)
    if model == "hermite":
        fit = CubicHermiteSpline(MID, F - F[0], V)
        return F[0] + fit(t), fit(t, 1)
    if model == "quadratic":
        fit = np.polynomial.Polynomial.fit(MID, F - F[0], 2)
        return F[0] + fit(t), fit.deriv()(t)
    raise ValueError(model)


def project(line, center, width):
    # Unit peak response to a Gaussian of this width in fractional power.
    mid = round(center)
    radius = int(np.ceil(10 * width + 0.5))
    xx = np.arange(-radius, radius + 1) + mid - center
    kernel = np.exp(-0.5 * (xx / width) ** 2)
    ref = np.exp(-0.5 * (xx / width - 6) ** 2) + np.exp(-0.5 * (xx / width + 6) ** 2)
    weights = kernel - ref * (kernel.sum() / ref.sum())
    weights /= kernel @ weights
    line = line.astype("f8")
    peak = np.correlate(line / np.median(line), weights, mode="valid")
    offset = np.arange(len(peak)) + radius - mid
    z = ndtri((rankdata(peak) - 0.5) / len(peak))
    return offset, peak, z


def rowsets(raw, scan, model):
    pos, speed = interpolate(scan, model)
    sig = WIDTH if scan % 2 else SIGMA[scan // 2]
    widths = np.hypot(sig, DT * speed / np.sqrt(12))
    return [
        project(line, (f - FIRST) / STEP, w / STEP)
        for line, f, w in zip(raw[scan], pos, widths)
    ]


def compare(allrows, rng):
    left = max(x[0][0] for x in allrows)
    right = min(x[0][-1] for x in allrows)
    offsets = np.arange(left, right + 1)
    assert left < 0 and right > 0
    z = np.stack([a[left - k[0] : right - k[0] + 1] for k, h, a in allrows])
    peaks = np.stack([a[left - k[0] : right - k[0] + 1] for k, a, h in allrows])
    chunks = z.reshape(-1, 4, len(offsets)).sum(axis=1)
    total = chunks.sum(axis=0) / np.sqrt(len(z))
    random = sum(x[rng.integers(len(offsets), size=NTRIAL)] for x in chunks) / np.sqrt(
        len(z)
    )
    rank = int(np.sum(total >= total[-left]))
    tail = rank / len(total)
    block_p = (1 + np.sum(random >= total[-left])) / (1 + NTRIAL)
    report = {
        "count": len(z),
        "offsets": len(total),
        "score": total[-left],
        "rank": rank,
        "p_same": tail,
        "p_blocks": block_p,
        "p_adjusted": min(1.0, 3 * max(tail, block_p)),
        "positive_blocks": np.sum(chunks[:, -left] > 0),
        "median_fractional_power": np.median(peaks[:, -left]),
        "peak_offset_hz": offsets[np.argmax(total)] * STEP,
    }
    return report, offsets, total, random, peaks


def main():
    raw = spectra()
    rng = np.random.default_rng(907331)
    out = []
    rows = []
    tests = []
    nearby = []
    for scan in (0, 2, 4):
        records = rowsets(raw, scan, "line")
        f, v = interpolate(scan, "line")
        for i, (off, p, z) in enumerate(records):
            k = np.searchsorted(off, 0)
            rows.append(
                {
                    "scan": scan,
                    "row": i,
                    "model": "on",
                    "hz": f[i],
                    "rate": v[i],
                    "fractional_power": p[k],
                    "score": z[k],
                }
            )
    on_height = np.median([r["fractional_power"] for r in rows])
    for model in ["quadratic", "chord", "hermite"]:
        allrows = []
        for scan in (1, 3):
            records = rowsets(raw, scan, model)
            allrows.extend(records)
            f, v = interpolate(scan, model)
            for i, (off, p, z) in enumerate(records):
                k = np.searchsorted(off, 0)
                rows.append(
                    {
                        "scan": scan,
                        "row": i,
                        "model": model,
                        "hz": f[i],
                        "rate": v[i],
                        "fractional_power": p[k],
                        "score": z[k],
                    }
                )
        for tag, group in [
            ("first", allrows[:16]),
            ("second", allrows[16:]),
            ("pooled", allrows),
        ]:
            stat, off, z, random, peak = compare(group, rng)
            out.append(dict(model=model, test=tag, **stat))
            for ix in np.flatnonzero(abs(off * STEP) < 600):
                nearby.append(
                    {
                        "model": model,
                        "test": tag,
                        "shift_hz": off[ix] * STEP,
                        "score": z[ix],
                    }
                )
            if tag != "pooled":
                continue
            # A local recovery diagnostic. Equal heights at each predicted center.
            # Use all common shifts beyond the unshifted template's main lobe.
            use = abs(off * STEP) > 4 * WIDTH
            threshold = max(
                np.quantile(z, 1 - 0.05 / 3), np.quantile(random, 1 - 0.05 / 3)
            )
            for frac in [0, 0.025, 0.05, 0.1, 0.15, 0.25, 0.5, 1.0]:
                projected = []
                for par, (_, pz, _) in zip(peak, group):
                    rank = np.searchsorted(np.sort(pz), par[use] + frac * on_height)
                    projected.append(
                        ndtri(np.minimum(rank + 0.5, len(pz) - 0.5) / len(pz))
                    )
                scores = np.sum(projected, axis=0) / np.sqrt(32)
                tests.append(
                    {
                        "model": model,
                        "fraction": frac,
                        "n": len(scores),
                        "median_on": on_height,
                        "threshold": threshold,
                        "power": np.mean(scores > threshold),
                    }
                )
    for name, source in [
        ("local", out),
        ("local_rows", rows),
        ("local_recovery", tests),
        ("local_profile", nearby),
    ]:
        pd.DataFrame(source).to_csv(
            ROOT / f"{name}.csv", index=False, float_format="%.8f"
        )
    print(pd.DataFrame(out).round(4).to_string(index=False))
    print(
        pd.DataFrame(tests)
        .pivot(index="fraction", columns="model", values="power")
        .round(3)
    )


if __name__ == "__main__":
    main()
