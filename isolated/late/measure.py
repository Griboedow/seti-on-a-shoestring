"""Fixed-box scores, empirical comparisons, localization and injections."""

import numpy as np
import pandas as pd
from fetch import ROOT

APERTURES = ("small_plane", "small_median", "large_plane", "large_median")


def sector(archive, meta):
    def get(label):
        return archive[f"s{meta.sector}_{label}"].astype(float)

    all_times = get("bjd")
    use = (get("quality") == 0) & (get("valid") == 1) & np.isfinite(all_times)
    time = all_times[use]
    flux = get("values")
    error = get("errors")
    level = get("sky")
    med = get("med")
    injected_level = get("sky_inj")
    injected_med = get("med_inj")
    y, x = np.indices((13, 13))
    dx, dy = x - meta.x, y - meta.y
    r = np.hypot(dx, dy)
    ring = (r > 3) & (r <= 5.9)
    design = np.stack([np.ones_like(x), dx, dy], axis=-1)

    def plane(z):
        a = np.linalg.lstsq(design[ring], z[ring], rcond=None)[0]
        return z - design @ a

    profile = np.exp(-0.5 * (r / 0.9) ** 2)
    fake = profile * meta.rate / profile.sum()
    expected = fake[r <= 2].sum()
    projected = plane(fake)

    def centroid(loss):
        z = np.where(r <= 2.4, np.maximum(loss, 0.0), 0.0)
        if z.sum() == 0:
            return np.nan, np.nan, np.inf, np.inf
        cx, cy = (z * x).sum() / z.sum(), (z * y).sum() / z.sum()
        return (
            cx,
            cy,
            np.hypot(cx - meta.x, cy - meta.y),
            np.hypot(cx - meta.other_x, cy - meta.other_y),
        )

    results = []
    for j, (step, stack) in enumerate(zip(get("slots").astype(int), get("stacks"))):
        pred = meta.center + step / 4
        lag = 24 * (time - pred)
        left = (lag >= -12) & (lag <= -4)
        right = (lag >= 4) & (lag <= 12)
        inside = abs(lag) <= 2
        n = inside.sum()
        info = {
            "sector": meta.sector,
            "slot": step,
            "center": pred,
            "total": (abs(all_times - pred) <= 2 / 24).sum(),
            "before": left.sum(),
            "n": n,
            "after": right.sum(),
        }
        if min(n, left.sum(), right.sum()) < 36:
            assert np.isnan(stack).all()
            results.append(dict(**info, covered=False, injected=False))
            continue
        a, b = flux[left], flux[right]
        scatter = np.vstack([a - np.median(a, axis=0), b - np.median(b, axis=0)])
        noise = np.maximum(
            1.4826 * np.median(abs(scatter - np.median(scatter, axis=0)), axis=0),
            np.median(error[left | right], axis=0),
        )
        left_mean = a.mean(axis=0)
        right_mean = b.mean(axis=0)
        initial = flux[inside].mean(axis=0)
        median_ref = (med[left].mean() + med[right].mean()) / 2
        ref_level = (np.median(level[left]) + np.median(level[right])) / 2
        for injected in (False, True):
            sky = injected_level if injected else level
            scalar = injected_med if injected else med
            shift = scalar[inside].mean() - med[inside].mean()
            in_mean = initial.copy()
            if injected:
                for k, rad in enumerate([1.5, 2.0]):
                    ap = r <= rad
                    in_mean[k * 2] -= projected[ap].sum()
                    in_mean[k * 2 + 1] -= fake[ap].sum() + shift * ap.sum()
            front = (left_mean - in_mean) / (noise * np.sqrt(1 / len(a) + 1 / n))
            back = (right_mean - in_mean) / (noise * np.sqrt(1 / len(b) + 1 / n))
            scores = np.minimum(front, back)
            losses = (left_mean + right_mean) / 2 - in_mean
            sky_level = np.median(sky[inside])
            row = dict(
                **info,
                covered=True,
                injected=injected,
                score=min(scores),
                sky=sky_level,
                sky_delta=abs(sky_level - ref_level),
                expected=expected,
                ratio=losses[2] / expected,
            )
            for label, score, loss in zip(APERTURES, scores, losses):
                row[label + "_z"] = score
                row[label + "_loss"] = loss
            image = stack + fake if injected else stack
            for key, loss in [
                ("plane", plane(image)),
                ("median", image - median_ref + scalar[inside].mean()),
            ]:
                cx, cy, d1, d2 = centroid(loss)
                row[key + "_x"] = cx
                row[key + "_y"] = cy
                row[key + "_offset"] = d1
                row[key + "_neighbor"] = d2
            results.append(row)
    q = pd.DataFrame(results)
    control = q[(q.slot != 0) & q.covered & ~q.injected]
    q["controls"] = len(control)
    q["upper"] = np.array([(control.score >= s - 1e-10).mean() for s in q.score])
    q.loc[~q.covered, "upper"] = np.nan
    q["level_limit"] = control.sky.median()
    q["change_limit"] = control.sky_delta.quantile(0.75)
    q["quiet"] = q.covered & (q.sky <= q.level_limit) & (q.sky_delta <= q.change_limit)
    q["location"] = (
        q.covered
        & (q.plane_offset <= 0.45)
        & (q.median_offset <= 0.45)
        & (q.plane_offset < q.plane_neighbor)
        & (q.median_offset < q.median_neighbor)
    )
    q["depth"] = q.ratio.between(0.4, 1.6)
    q["timed"] = q.covered & (q.score >= 5) & (q.controls >= 40) & (q.upper <= 0.01)
    q["image"] = q.timed & q.depth & q.location
    q["passed"] = q.image & q.quiet
    return q


def run():
    with np.load(ROOT / "measurements.npz", allow_pickle=False) as archive:
        rows = [sector(archive, meta) for meta in pd.read_csv(ROOT / "files.csv").itertuples()]
    z = pd.concat(rows, ignore_index=True)
    predicted = z[(z.slot == 0) & ~z.injected].copy()
    predicted.to_csv(ROOT / "predictions.csv", index=False, float_format="%.13g")
    z.to_csv(
        ROOT / "trials.csv.gz",
        index=False,
        float_format="%.13g",
        compression={"method": "gzip", "mtime": 0},
    )
    counts = []
    for (s, added), q in z[(z.slot != 0) & z.covered].groupby(["sector", "injected"]):
        counts.append(
            {
                "sector": s,
                "injected": added,
                "windows": len(q),
                "timed": q.timed.sum(),
                "localized": q.image.sum(),
                "quiet": q.quiet.sum(),
                "passed": q.passed.sum(),
            }
        )
    power = pd.DataFrame(counts)
    power.to_csv(ROOT / "power.csv", index=False)
    print(predicted.set_index("sector").T.to_string())
    print(power.to_string(index=False))


if __name__ == "__main__":
    run()
