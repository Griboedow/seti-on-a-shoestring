"""Exploratory focal-plane and subpixel corrections learned only from calibrators.

One model per season and band. No target, comparison-star, time, flux-dependent
or orbital-phase predictors. Use cross-validation grouped by calibrator identity.
"""

import numpy as np
import pandas as pd

from analyze import fit, mad, scans, summary
from prepare import ROOT, SCRATCH, TARGET
from shared import F0, save


def design(frame):
    x, y = frame.x.to_numpy(), frame.y.to_numpy()
    u, v = (x - 507.5) / 508, (y - 507.5) / 508
    sx, sy = 2 * np.pi * x, 2 * np.pi * y
    spatial = [
        np.ones(len(x)),
        u,
        v,
        u * v,
        u * u - 1 / 3,
        v * v - 1 / 3,
        np.sign(u),
        np.sign(v),
    ]
    periodic = [np.ones(len(x))]
    for a in [sx, sy, sx + sy, sx - sy, 2 * sx, 2 * sy]:
        periodic.extend((np.cos(a), np.sin(a)))
    return np.column_stack([a * b for a in spatial for b in periodic])


def model(x, y):
    # Fixed regularization and Huber transition at a 6% log-flux residual.
    w = np.ones(len(x))
    for _ in range(10):
        b = np.linalg.solve((x.T * w) @ x + 10 * np.eye(x.shape[1]), (x.T * w) @ y)
        w = 0.06 / np.maximum(np.abs(y - x @ b), 0.06)
    return b


def calibrators():
    files = pd.read_csv(ROOT / "frames.csv")
    q = []
    for r in files.itertuples():
        for b in (1, 2):
            stem = f"{r.scan_id}{r.frame_num:03d}-w{b}"
            raw = pd.read_csv(SCRATCH / f"{stem}-all.csv")
            a = raw[raw.role.eq("cal") & raw.method.eq("primary") & raw.ok].copy()
            a["ratio"] = a.raw / (F0[b] * 10 ** (-0.4 * a.mag))
            a["ratio"] /= a.ratio.median()
            q.append(a[a.ratio > 0])
    return pd.concat(q, ignore_index=True)


def apply(cal, sample):
    x = design(cal)
    y = np.log(cal.ratio.to_numpy())
    test = design(sample)
    d = np.zeros_like(y)
    group = pd.factorize(cal.designation, sort=True)[0] % 5
    for fold in range(5):
        val = group == fold
        d[val] = x[val] @ model(x[~val], y[~val])
    correction = test @ model(x, y)
    corrected = sample.copy()
    for col in ["flux", "flux_added"]:
        corrected[col] = sample[col] / np.exp(correction)
    res = {
        "n_cal": len(y),
        "n_distinct": cal.designation.nunique(),
        "mad_before": mad(y),
        "mad_after": mad(y - d),
        "target_peak_log_gain": np.max(
            np.abs(correction[sample.designation.eq(TARGET).values])
        ),
    }
    return corrected, res


def main():
    cat = calibrators()
    phot = pd.read_csv(ROOT / "photometry.csv").query("method=='primary'")
    output = []
    details = []
    for (run, b), s in phot.groupby(["run", "band"]):
        c = cat[(cat.run == run) & (cat.band == b)]
        frame, info = apply(c, s)
        frame["method"] = "field"
        band = scans(frame)
        table = pd.DataFrame([fit(g) for _, g in band.groupby("designation")])
        observed = summary(table)
        output.append({**observed, **info})
        details.append(table[table.usable])
    s = pd.DataFrame(output)
    save(s, "field_check.csv")
    save(pd.concat(details), "field_harmonics.csv")
    print(
        s[
            [
                "run",
                "band",
                "nctrl",
                "n_distinct",
                "mad_before",
                "mad_after",
                "signed_mJy",
                "err_mJy",
                "upper_mJy",
                "target_peak_log_gain",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
