"""Held-out NIRSpec visits and independent infrared band contrasts."""
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.interpolate import make_interp_spline
from scipy.stats import norm, chi2

from acquire import CACHE
from lab import bands
from signals import columns, combine, covariance, fit, gls, select, spectra

VISITS = ["C1", "C2", "C3"]
PIPELINES = ["Eureka", "exoTEDRF"]
MODES = {"physical": {}, "SPARTA": {"model": "SPARTA"}, "digitized": {"model": None},
         "correlated": {"corr": .5}, "hydrocarbons": {"blend": True},
         "upper": {"trace": "upper"}, "lower": {"trace": "lower"}}


@lru_cache(maxsize=None)
def baseline(pipeline):
    tab = pd.read_csv(CACHE / f"scarlet_model_{pipeline}_baseline.csv")
    x, y = tab.wave_um.to_numpy(), tab["50thperc"].to_numpy()
    return make_interp_spline(x, y - y.mean(), k=1).antiderivative()


def atmospheric_fit(rows, model="exoTEDRF", corr=0., blend=False,
                    trace="median", stretch=1., species="DMS"):
    if model is None:
        return fit(rows, "near", species=species, corr=corr, blend=blend, trace=trace, stretch=stretch)
    x, w, y, error = columns(rows)
    antiderivative = baseline(model)
    profile = (antiderivative(x + w) - antiderivative(x - w)) / (2 * w)
    design = [np.ones(len(x)), x - x.mean(), profile]
    if blend:
        design += [bands(x, w, alt) for alt in ["C2H6", "C2H4"] if alt != species]
    shape = bands(x, w, species, trace=trace, stretch=stretch)
    return gls(y, shape, np.stack(design, axis=1), covariance(x, error, corr))


def visits():
    return pd.read_csv(CACHE / "visits.csv")


def visit_rows(tab, pipeline, visit):
    return select(tab.loc[tab.visit == visit], "near", pipeline)


def contrast(rows, lo, hi, band_lo, band_hi):
    x, w, y, e = columns(rows[rows.wave_um.between(lo, hi)])
    frac = np.clip(np.minimum(x + w, band_hi) - np.maximum(x - w, band_lo), 0., 2 * w) / (2 * w)
    return gls(y, frac, np.stack([np.ones(len(x)), x - x.mean()], axis=1), np.diag(e ** 2))


def controls(tab):
    obs = []
    windows = [
        ("CH4_3.3", "NRS1", VISITS, 2.95, 3.65, 3.20, 3.45),
        ("CO2_4.3", "NRS2", VISITS, 3.95, 4.70, 4.20, 4.40),
        ("CH4_2.3", "NRS2", ["B1", "B2"], 2.27, 2.67, 2.30, 2.42),
    ]
    for label, detector, codes, lo, hi, a, b in windows:
        for pipeline in PIPELINES:
            for visit in codes:
                rows = tab[(tab.visit == visit) & (tab.pipeline == pipeline) & (tab.detector == detector)]
                f = contrast(rows, lo, hi, a, b)
                obs.append(dict(band=label, pipeline=pipeline, detector=detector, visit=visit,
                                lo=lo, hi=hi, band_lo=a, band_hi=b, contrast_ppm=f.coef,
                                se_ppm=f.error, z=f.z, chi2=f.chisq, dof=f.dof,
                                z_inflated=f.z/max(1., np.sqrt(f.chisq / f.dof))))
    # NIRISS overlaps the 2.3-micron control and was observed on another date.
    orig = spectra()
    for pipeline in ["exoTEDRF", "Stevenson"]:
        rows = orig[(orig.pipeline == pipeline) & (orig.detector == "O1")]
        f = contrast(rows, 2.27, 2.67, 2.30, 2.42)
        obs.append(dict(band="CH4_2.3", pipeline=pipeline, detector="O1", visit="A1",
                        lo=2.27, hi=2.67, band_lo=2.30, band_hi=2.42, contrast_ppm=f.coef,
                        se_ppm=f.error, z=f.z, chi2=f.chisq, dof=f.dof,
                        z_inflated=f.z/max(1., np.sqrt(f.chisq / f.dof))))
    result = pd.DataFrame(obs)
    result.to_csv("band_controls.csv", index=False, float_format="%.9g")
    paired = []
    for (band, pipeline), sub in result[result.visit.isin(["C2", "C3", "B1", "B2"])].groupby(
            ["band", "pipeline"]):
        assert len(sub) == 2
        a, se = combine(sub.contrast_ppm, sub.se_ppm)
        err = sub.se_ppm * np.maximum(1., np.sqrt(sub.chi2 / sub.dof))
        inflated, inflated_se = combine(sub.contrast_ppm, err)
        paired.append(dict(band=band, pipeline=pipeline, visits="+".join(sub.visit),
                           contrast_ppm=a, se_ppm=se, z=a/se, inflated_ppm=inflated,
                           inflated_se=inflated_se, inflated_z=inflated/inflated_se))
    pd.DataFrame(paired).to_csv("paired_controls.csv", index=False, float_format="%.9g")
    return result


def main():
    tab = visits()
    stats, pooled = [], []
    for mode, option in MODES.items():
        for pipeline in PIPELINES:
            fits = []
            for key in VISITS:
                rows = visit_rows(tab, pipeline, key)
                f = atmospheric_fit(rows, **option)
                fits.append(f)
                stats.append(dict(visit=key, mode=mode, pipeline=pipeline, bins=len(rows),
                                  coef=f.coef, se=f.error, z=f.z, p=f.p,
                                  chi2=f.chisq, dof=f.dof, fit_p=chi2.sf(f.chisq, f.dof),
                                  se_inflated=f.error * max(1., np.sqrt(f.chisq / f.dof))))
            a = np.array([f.coef for f in fits[1:]])
            e = np.array([f.error for f in fits[1:]])
            mean, se = combine(a, e)
            mean2, se2 = combine(a, [r["se_inflated"] for r in stats[-2:]])
            pooled.append(dict(mode=mode, pipeline=pipeline, visits="C2+C3",
                               coef=mean, se=se, z=mean/se, p=norm.sf(mean/se),
                               difference_z=(a[0]-a[1])/np.hypot(*e),
                               inflated_coef=mean2, inflated_se=se2, inflated_z=mean2/se2))
    df, pairs = pd.DataFrame(stats), pd.DataFrame(pooled)
    df.to_csv("visit_fits.csv", index=False, float_format="%.10g")
    pairs.to_csv("held_out.csv", index=False, float_format="%.10g")
    print(df.query("mode == 'physical'").round(3).to_string(index=False))
    print(pairs[["mode", "pipeline", "coef", "se", "z", "p", "inflated_z"]].round(3).to_string(index=False))
    result = controls(tab)
    print(result.loc[result.pipeline == "Eureka",
                     ["band", "visit", "contrast_ppm", "se_ppm", "z", "z_inflated"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
