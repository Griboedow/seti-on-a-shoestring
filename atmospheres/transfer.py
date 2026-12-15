"""Explore how well the original, DMS-free atmosphere predicts later visits.

Use the same control windows as in visits.py. These are exploratory checks
after inspecting the broad-band contrasts, not new independent detections.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from signals import columns, combine, gls, covariance
from visits import baseline, PIPELINES, visits

WINDOWS = {
    "CH4_3.3": ("NRS1", ["C2", "C3"], 2.95, 3.65, 3.20, 3.45),
    "CO2_4.3": ("NRS2", ["C2", "C3"], 3.95, 4.70, 4.20, 4.40),
    "CH4_2.3": ("NRS2", ["B1", "B2"], 2.27, 2.67, 2.30, 2.42),
}


def fitted(data, band, pipeline, model="exoTEDRF", stretch=1., corr=0., extra=None):
    detector, codes, lo, hi, a, b = WINDOWS[band]
    responses, parts = [], []
    integral = baseline(model)
    for code in codes:
        rows = data[(data.visit == code) & (data.pipeline == pipeline)
                    & (data.detector == detector) & data.wave_um.between(lo, hi)]
        x, w, y, error = columns(rows)
        left, right = (x - w) / stretch, (x + w) / stretch
        shape = (integral(right) - integral(left)) / (right - left)
        design = [np.ones(len(x)), x - x.mean()]
        if extra == "quadratic":
            design.append((x - x.mean()) ** 2)
        if extra == "band":
            design.append(np.clip(np.minimum(x + w, b) - np.maximum(x - w, a), 0., 2 * w) / (2 * w))
        f = gls(y, shape, np.stack(design, axis=1), covariance(x, error, corr))
        responses.append(f)
        partial = (f.cov @ f.weights) / (f.error ** 2)
        residual = y - f.model + f.coef * partial
        parts.append(f.weights * residual)
    return responses, parts


def pair(f):
    a, e = combine([r.coef for r in f], [r.error for r in f])
    return a, e, a/e


def wild(f, parts, rng, width=5, n=19999):
    # Independently reflect the residuals in consecutive blocks. This probes
    # dependence on local wavelength runs and a handful of strong channels.
    projected = []
    for model, p in zip(f, parts):
        bins = np.add.reduceat(p, np.arange(0, len(p), width))
        draw = rng.choice([-1., 1.], size=(n, len(bins)))
        projected.append((draw @ bins) / model.error ** 2)
    statistic = sum(r.coef / r.error ** 2 for r in f)
    null = np.sum(projected, axis=0)
    return (1 + np.sum(null >= statistic - 1e-10)) / (1. + n)


def main():
    data = visits()
    rng = np.random.default_rng(312082)
    options = dict(reference={}, alternative={"model": "SPARTA"}, correlated={"corr": .5},
                   quadratic={"extra": "quadratic"}, remove_band={"extra": "band"})
    records, controls = [], []
    for pipeline in PIPELINES:
        for band in WINDOWS:
            actual = None
            for key, opt in options.items():
                models, parts = fitted(data, band, pipeline, **opt)
                a, e, z = pair(models)
                if key == "reference":
                    actual = z
                records.append(dict(band=band, pipeline=pipeline, mode=key, scale=a, se=e, z=z,
                                    p_one_sided=norm.sf(z), p_block5=wild(models, parts, rng),
                                    p_block10=wild(models, parts, rng, 10), first_z=models[0].z,
                                    second_z=models[1].z, chi2=sum(r.chisq for r in models),
                                    dof=sum(r.dof for r in models)))
            for shift in range(-60, 61):
                stretch = 1. + shift / 1000.
                models, _ = fitted(data, band, pipeline, stretch=stretch)
                z = pair(models)[2]
                controls.append(dict(band=band, pipeline=pipeline, stretch=stretch,
                                     z=z, above_nominal=(z > actual + 1.e-10)))
    d, t = pd.DataFrame(records), pd.DataFrame(controls)
    d.to_csv("atmosphere_transfer.csv", index=False, float_format="%.9g")
    t.to_csv("atmosphere_shifts.csv", index=False, float_format="%.9g")
    print(d.loc[d["mode"].isin(["reference", "remove_band"])].round(5).to_string(index=False))
    print(t.groupby(["pipeline", "band"]).above_nominal.sum().to_string())


if __name__ == "__main__":
    main()
