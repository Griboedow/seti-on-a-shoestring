"""Transplant an unbroken off-window trend onto independent same-exposure stars."""

import numpy as np
import pandas as pd

from panels import load
from series import FIELDS, TERMS, blocks, save, target_quarter


def arm(q, panel, ep, j, first, stop, field, envelope=None):
    # All array indices are absolute cadence numbers minus a common origin.
    i = np.arange(first, stop)
    weight = q.weights[ep][j, i]
    total = weight.sum()
    a = np.arange(len(q.cad))
    use = q.raw["good"] & ~q.guard
    left_edge, right_edge = (first, stop) if envelope is None else envelope
    left = use & (a >= left_edge - 73) & (a <= left_edge - 25)
    right = use & (a >= right_edge - 1 + 25) & (a <= right_edge - 1 + 73)
    observed = weight @ q.target[field]["ppm"][i] / total
    basic = {
        "quarter": q.q,
        "episode": ep,
        "arm": TERMS[j],
        "field": field,
        "first": q.cad[first],
        "last": q.cad[stop - 1],
        "nleft": left.sum(),
        "nright": right.sum(),
        "weight": total,
        "observed_ppm": observed,
    }
    if min(left.sum(), right.sum()) < 8:
        return {**basic, "usable": False}, []
    # A straight line is inferred entirely outside the rolling windows.
    v = q.raw[FIELDS[field]] / q.target[field]["med"] * 1.0e6
    slope = (np.median(v[right]) - np.median(v[left])) / (
        np.median(a[right]) - np.median(a[left])
    )
    native = panel["own"] & q.raw["valid"][None, :]
    both = panel["good"]
    y = panel[field]
    truth = []
    effect = []
    for k in i:
        h = np.arange(max(0, k - 24), min(len(a), k + 25))
        lag = h - k
        t0, t1 = [np.median(lag[good[h]]) for good in (q.raw["valid"], q.raw["good"])]
        truth.append([-t0 * slope, -t1 * slope])
        before, after = [], []
        for good in (native, both):
            ok = good[:, h]
            x = np.where(ok, y[:, h], np.nan)
            visible = good[:, k] & (np.sum(ok, axis=1) >= 7)
            row = x[:, lag == 0].ravel()
            raw = row - np.nanmedian(x, axis=1)
            perturbed = row - np.nanmedian(x + slope * lag, axis=1)
            before.append(np.where(visible, raw, np.nan))
            after.append(np.where(visible, perturbed, np.nan))
        effect.append(
            [before[1] - before[0], after[0] - before[0], after[1] - before[1]]
        )
    clean, masked = weight @ np.asarray(truth) / total
    values = np.asarray(effect)
    avail = np.all(np.isfinite(values), axis=1)
    cover = weight @ avail
    keep = cover >= 0.8 * total - 1.0e-10
    denom = cover[keep]
    matrix = np.einsum("i,ijk->jk", weight, np.nan_to_num(values[:, :, keep])) / denom
    base, unmasked, added = matrix
    gap = added - unmasked
    info = {
        **basic,
        "usable": True,
        "slope": slope,
        "noiseless_quality": clean,
        "noiseless_masked": masked,
        "n_stars": keep.sum(),
    }
    for key, u in [
        ("raw_gap", base),
        ("inject_quality", unmasked),
        ("inject_masked", added),
        ("gap_response", gap),
    ]:
        for prob, name in [(0.10, "p10"), (0.50, "p50"), (0.90, "p90")]:
            info[f"{key}_{name}"] = np.quantile(u, prob)
    info["remaining_ppm"] = observed - np.median(added)
    rows = [
        {
            "quarter": q.q,
            "episode": ep,
            "arm": TERMS[j],
            "field": field,
            "first": q.cad[first],
            "kic": k,
            "raw_gap": raw,
            "quality_change": x,
            "masked_change": y0,
            "gap_response": z,
        }
        for k, raw, x, y0, z in zip(panel["kic"][keep], base, unmasked, added, gap)
    ]
    return info, rows


def main():
    summary = []
    individuals = []
    for num in (10, 15):
        q = target_quarter(num)
        panel = load("local", num)
        for ep, w in q.weights.items():
            for j in range(4):
                for left, right in blocks(w[j] > 0):
                    for band in ["PDC", "SAP"]:
                        a, b = arm(q, panel, ep, j, left, right, band)
                        summary.append(a)
                        individuals.extend(b)
    d = pd.DataFrame(summary)
    save(d, "transplant.csv")
    save(pd.DataFrame(individuals), "transplant_stars.csv")
    cols = [
        "episode",
        "field",
        "arm",
        "first",
        "nleft",
        "nright",
        "slope",
        "observed_ppm",
        "noiseless_masked",
        "inject_quality_p50",
        "inject_masked_p50",
        "gap_response_p50",
        "remaining_ppm",
    ]
    print(
        d[(d.field == "PDC") | (d.arm == "direct")][cols]
        .round(1)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
