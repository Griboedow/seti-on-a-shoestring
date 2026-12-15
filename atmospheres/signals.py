"""Local GLS fingerprints and held-out comparisons for K2-18 b.

The amplitudes are in ppm per unit of the approximate lab-based template.
No data from different reductions of the same pixels are pooled.
"""
from dataclasses import dataclass
from itertools import product

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.stats import norm, chi2

from lab import bands
from acquire import CACHE

REGIONS = {"near": ("NRS1", 3.15, 3.60), "blue": ("MIRI", 6.10, 8.40),
           "red": ("MIRI", 8.40, 10.50)}
REFERENCE = {"near": "exoTEDRF", "blue": "JExoRES", "red": "JExoRES"}
OPTIONS = dict(reference={}, constant={"degree": 0}, red_noise={"corr": .5},
               weak={"scale": 100.}, saturated={"scale": 1.},
               hydrocarbons={"blend": True}, no_methane={"methane": False},
               lower_trace={"trace": "lower"}, upper_trace={"trace": "upper"})
SPECIES = ("DMS", "C2H6", "C2H4")


@dataclass
class Fit:
    coef: float
    error: float
    z: float
    p: float
    chisq: float
    dof: int
    weights: np.ndarray
    shape: np.ndarray
    cov: np.ndarray
    model: np.ndarray


def spectra():
    return pd.read_csv(CACHE / "spectra.csv")


def select(tab, region, pipeline):
    detector, lo, hi = REGIONS[region]
    return tab.loc[(tab.detector == detector) & (tab.pipeline == pipeline)
                   & (tab.wave_um >= lo) & (tab.wave_um < hi)].copy()


def columns(rows):
    return [rows[key].to_numpy() for key in ["wave_um", "half_width_um", "depth_ppm", "error_ppm"]]


def covariance(x, error, corr):
    # A deliberately short-range positive covariance for a sensitivity test.
    # This is not a measured JWST covariance kernel.
    dist = np.abs(x[:, None] - x[None, :]) / np.median(np.diff(x))
    return np.outer(error, error) * ((1. - corr) * np.eye(len(x)) + corr * np.exp(-dist / 2.))


def gls(y, template, design, cov):
    # Partial out nuisance columns in whitened space. The returned linear
    # weights permit direct checks on injections and smooth stellar signals.
    lower = np.linalg.cholesky(cov)
    def white(data):
        return solve_triangular(lower, data, lower=True, check_finite=False)
    t = white(template)
    d = white(design)
    q, singular, _ = np.linalg.svd(d, full_matrices=False)
    rank = int(np.sum(singular > singular[0] * 1e-10))
    q = q[:, :rank]
    residual = t - q @ (q.T @ t)
    power = residual @ residual
    if power < 1e-15:
        raise ValueError("Degenerate target template")
    err = 1. / np.sqrt(power)
    weights = solve_triangular(lower.T, residual / power, lower=False, check_finite=False)
    coef = weights @ y
    z = coef / err
    wy = white(y)
    model = lower @ (q @ (q.T @ wy) + residual * coef)
    diff = white(y - model)
    return Fit(coef, err, z, norm.sf(z), diff @ diff, len(y) - rank - 1, weights,
               template, cov, model)


def fit(rows, region, species="DMS", degree=1, corr=0., scale=10., trace="median",
        blend=False, methane=True, stretch=1.):
    x, w, y, error = columns(rows)
    nuisance = [((x - x.mean()) / np.ptp(x)) ** order for order in range(degree + 1)]
    if methane and region != "red" and species != "CH4":
        nuisance.append(bands(x, w, "CH4", 10., trace))
    if blend:
        for alt in ["C2H6", "C2H4"]:
            if alt != species and (region != "red" or alt != "C2H6"):
                nuisance.append(bands(x, w, alt, 10., trace))
    shape = bands(x, w, species, scale, trace, stretch)
    return gls(y, shape, np.stack(nuisance, axis=1), covariance(x, error, corr))


def combine(coefs, errors):
    a, e = np.array(coefs), np.array(errors)
    weights = e ** -2
    coefficient = (a @ weights) / weights.sum()
    error = weights.sum() ** -.5
    return coefficient, error


def combined_record(fits):
    amps = np.array([f.coef for f in fits])
    errors = np.array([f.error for f in fits])
    a, e = combine(amps, errors)
    train, train_se = combine(amps[:2], errors[:2])
    different = ((amps - a) / errors) @ ((amps - a) / errors)
    return dict(conjunction_p=max(f.p for f in fits), common=a, common_se=e,
                common_z=a / e, consistency_chi2=different, consistency_p=chi2.sf(different, 2),
                shorter=train, shorter_se=train_se, red=amps[2], red_se=errors[2],
                red_minus_prediction_z=(amps[2] - train) / np.hypot(errors[2], train_se),
                red_logscore_gain=(amps[2] ** 2 - (amps[2] - train) ** 2) / (2 * errors[2] ** 2))


def measurements(tab):
    results, details, deletions, combined = [], [], [], []
    pipelines = {det: list(tab.loc[tab.detector == det, "pipeline"].unique())
                 for det in ["MIRI", "NRS1"]}
    for mode, option in OPTIONS.items():
        by_region = {}
        for region, (det, _, _) in REGIONS.items():
            for pipeline in pipelines[det]:
                rows = select(tab, region, pipeline)
                for species in (SPECIES if mode == "reference" else ["DMS"]):
                    if region == "red" and species == "C2H6":
                        continue
                    f = fit(rows, region, species, **option)
                    results.append(dict(pipeline=pipeline, detector=det, region=region, mode=mode,
                                        species=species, bins=len(rows), coef=f.coef, se=f.error,
                                        z=f.z, p=f.p, chi2=f.chisq, dof=f.dof,
                                        fit_p=chi2.sf(f.chisq, f.dof)))
                    if species != "DMS":
                        continue
                    by_region[region, pipeline] = f
                    if mode == "reference":
                        for i, row in enumerate(rows.itertuples()):
                            omitted = fit(rows.drop(row.Index), region)
                            deletions.append(dict(pipeline=pipeline, region=region,
                                                  omitted_um=row.wave_um, coef=omitted.coef,
                                                  se=omitted.error, z=omitted.z))
                            details.append(dict(region=region, pipeline=pipeline,
                                                wave_um=row.wave_um, shape=f.shape[i],
                                                weight=f.weights[i], fitted_ppm=f.model[i]))
        for near, mir in product(pipelines["NRS1"], pipelines["MIRI"]):
            refs = [by_region["near", near], by_region["blue", mir], by_region["red", mir]]
            combined.append(dict(mode=mode, nrs1=near, miri=mir, **combined_record(refs)))
    for path, records in [("fits", results), ("influence", deletions),
                          ("predictions", combined), ("reference_bins", details)]:
        pd.DataFrame(records).to_csv(path + ".csv", index=False, float_format="%.10g")
    df = pd.DataFrame(results)
    print(df.query("mode == 'reference' and species == 'DMS'").pivot(
        index="pipeline", columns="region", values="z").round(3).to_string())
    print(pd.DataFrame(combined).query("nrs1 == 'exoTEDRF' and miri == 'JExoRES'").round(3).to_string(index=False))


if __name__ == "__main__":
    measurements(spectra())
