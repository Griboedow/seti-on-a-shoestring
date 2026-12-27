"""Recompute published diagnostics from the tracked tables, without new selections."""

from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return pd.read_csv(ROOT / path)


def fit(phase, flux, weight):
    angle = 2 * np.pi * np.asarray(phase)
    design = np.column_stack((np.ones(len(angle)), np.cos(angle), np.sin(angle)))
    w = np.sqrt(np.asarray(weight))
    mean, x, y = np.linalg.lstsq(design * w[:, None], flux * w, rcond=None)[0]
    return mean, np.hypot(x, y) / mean


def wise():
    scores = read("shortwave/hosts/scores.csv")
    assert scores.primary.sum() == 312 and not scores.loc[scores.primary, "excess"].any()
    assert not scores.loc[scores.id == 1005873614080407296, "primary"].item()
    raw = read("phase/wise.csv").query("source == 'LHS1817' and quality")
    expected = read("phase/harmonics.csv").query("source == 'LHS1817'")
    for run, band in [("four", 2), ("three", 2), ("four", 3)]:
        frames = raw[(raw.run == run) & (raw.band == band)]
        rows = []
        for _, group in frames.groupby("scan_id"):
            w = 1 / group.sigflux**2
            t, flux = np.average(group[["bjd", "flux"]], weights=w, axis=0)
            rows.append((t, flux, w.sum()))
        time, flux, weight = np.array(rows).T
        # The original published period belongs to this particular comparison.
        _, amplitude = fit((time - 2458357.72859) / 0.30992678, flux, weight)
        ref = expected[(expected.run == run) & (expected.band == band)].iloc[0]
        assert len(rows) == ref.n
        assert_allclose(amplitude, ref.frac, atol=2e-6)
        print(f"WISE {run} W{band}: {len(rows)} scans, semiamplitude {amplitude:.2%}")


def fading():
    # The later analysis used a refined spectroscopic clock. Refit all target
    # visits from individual W2 scans, retaining the archived comparison fits.
    scans = read("floor/target.csv")
    scans["visit"] = scans.mjd.diff().gt(10).cumsum()
    means = read("floor/fits.csv").pivot(index="star", columns="visit", values="mean")
    visits = list(scans.groupby("visit"))
    assert len(visits) == 23 and len(scans) == 316
    for v, group in visits:
        value, _ = fit(group.phase, group.y, group.w)
        assert_allclose(value, means.loc[0, v], rtol=1e-10)
    others = means.drop(0)
    controls = read("floor/matched_controls.csv").set_index("star")
    ranked = controls.drop(0)[["march", "september"]].dropna().min(axis=1)
    assert len(ranked) == 250 and np.isclose(ranked.max(), 0.02602447344)
    for early, band in enumerate(["march", "september"]):
        refs = others[others[early].notna() & (others.iloc[:, 2:].count(axis=1) >= 10)]
        ratios = refs.iloc[:, 2:].div(refs[early], axis=0)
        scales = ratios.median()
        assert len(refs) == 250 and scales.count() == 21
        loss = 1 - (means.loc[0, 2:] / scales).median() / means.loc[0, early]
        # Leave each field star out of its own calibration.
        placebo = [1 - (row / ratios.drop(key).median()).median()
                   for key, row in ratios.iterrows()]
        assert max(placebo) < loss
        assert round(100 * loss, 2) == [4.24, 4.64][early]

        initial = visits[early][1]
        bright, faint = [], []
        for row in initial.itertuples():
            late = []
            for v, group in visits[2:]:
                gap = abs((group.phase - row.phase + .5) % 1 - .5)
                if gap.min() <= .025:
                    late.append(group.y.loc[gap.idxmin()] / scales[v])
            if len(late) >= 4:
                delta = row.y - np.median(late)
                if min(row.phase, 1 - row.phase) <= .125:
                    bright.append(delta)
                elif abs(row.phase - .5) <= .125:
                    faint.append(delta)
        assert min(len(bright), len(faint)) >= 2
        contrast = (np.mean(bright) - np.mean(faint)) / initial.y.mean()
        assert_allclose(contrast, controls.loc[0, band], atol=1e-9)
        print(f"{band}: loss {loss:.2%}, largest placebo {max(placebo):.2%}, "
              f"phase contrast {contrast:.2%} from {len(bright)} + {len(faint)} scans")


def other_bands():
    edge = read("edge/thresholds.csv")
    stars = read("edge/comparison.csv").query("eligible")
    assert len(stars) == 85 and stars.contrast.max() < edge.contrast.min()
    matches = read("sodium/comparison.csv").query("both")
    assert len(matches) == 31 and not matches.match.any() and matches.injected.sum() == 17
    binary = read("magnetic/comparison.csv")
    comparison = binary[(binary.later_n >= 5) & binary.frac2.notna()
                        & ~binary.group.isin(["nearby", "target"])]
    target = binary.loc[binary.name == "LHS 1817"].iloc[0]
    ratio = target.frac2 / target.later_frac
    assert len(comparison) == 84 and comparison.later_inject_detect.ge(.8).sum() == 21
    assert ratio > (comparison.frac2 / comparison.later_frac).max()
    print(f"W2 amplitude ratio {ratio:.2f}, 84 controls, 21 with high injection recovery")
    print("SPHEREx red rise:", *(f"{v:.2%}" for v in edge.contrast))

    maps = read("heatfront/radio/peaks.csv")
    assert maps.start_utc.nunique() == 4 and len(maps) == 6
    quick = maps[maps["map"].str.startswith("ql")].sort_values("start_utc")
    assert quick.peak.is_monotonic_decreasing
    low = (quick.peak - 4 * quick.noise) / 1.1
    high = (quick.peak + 4 * quick.noise) / .9
    # A single bright first visit plus the same flux on all other dates.
    assert low.iloc[1:].max() <= 1.8 <= high.iloc[1:].min() < low.iloc[0]
    print(f"VLASS visits 2–4 admit a constant {low.iloc[1:].max():.3f} "
          f"to {high.iloc[1:].min():.3f} mJy under the published allowances")


def c48():
    d = read("companions/c48_validation.csv")
    x, y = d.predicted_mas.to_numpy(), d.measured_mas.to_numpy()
    gain = 1 - np.sum((y-x)**2) / (y @ y)
    scale = (x @ y) / (x @ x)
    r = read("companions/epochs.csv").query("code == 'C48'").iloc[0]
    assert len(x) == 30 and d.group.nunique() == 18 and r.phase_p < .05 / 62
    assert_allclose([gain, scale], [r.valid_gain / r.valid_rss0, r.valid_scale])
    assert not read("companions/rvs_validation.csv").query("code == 'C48'").passes.item()
    trials = read("companions/rvs_injections.csv").query(
        "code == 'C48' and injected_scale == 1")
    assert trials.groupby("true_mode").size().to_dict() == {"mean": 150, "median": 150}
    passes = trials[trials.passes.eq(1) & trials.right_sign.eq(1)]
    assert passes.groupby("true_mode").size().to_dict() == {"mean": 1, "median": 1}
    print(f"C48 astrometry: squared error reduced by {gain:.2%}, scale {scale:.3f}")


def other_sources():
    prediction = read("photosphere/validation.csv").query(
        "mode == 'optical600' and estimate == 'RP_W3' and cut == 'available'").iloc[0]
    residual = prediction.predicted - prediction.two_source
    field = read("photosphere/held_out.csv").RP_W3_delta.dropna()
    assert len(field) == 966 and (field >= residual).sum() == 5
    print(f"HD 202410 B: W3 excess {10**(.4 * residual) - 1:.2%}, 5/966 field stars as high")
    blanks = read("lowmass/wise_blanks.csv").query("phase == 3 and used")["gaussian_6.5_mJy"]
    visit = read("lowmass/wise_summary.csv").query("phase == 3 and mode == 'gaussian_6.5'").iloc[0]
    assert len(blanks) == 937 and (blanks >= visit.target_mJy - visit.no_excess_mJy).sum() == 300
    print("Gaia DR3 2981818948336660224: 300/937 September blanks as high as the residual")

    dips = pd.concat([read(f"reprocess/{stage}_events.csv") for stage in ("early", "reserve")])
    dips = dips.merge(read("reprocess/selection.csv")[["mon", "role"]],
                      on="mon", validate="m:1").query("role == 'dipper'")
    bright = dips[["raw36", "raw45", "cal36", "cal45"]].ge(.02).all(axis=1)
    assert len(dips) == 56 and dips.mon.nunique() == 17
    assert sorted(dips[bright].mon) == ["CSIMon-000619", "CSIMon-001144"]
    assert (dips[["cal36", "cal45"]] < 0).all(axis=1).sum() == 49

    fits = read("atmospheres/visit_fits.csv").query("mode == 'physical' and visit != 'C1'")
    for name, group in fits.groupby("pipeline"):
        assert set(group.visit) == {"C2", "C3"}
        w = group.se**-2
        z = (w @ group.coef) / np.sqrt(w.sum())
        assert round(z, 2) == {"Eureka": .51, "exoTEDRF": -1.31}[name]
        print(f"K2-18 b, {name}, held-out DMS coefficient in standard errors: {z:+.2f}")
    red = read("atmospheres/fits.csv").query(
        "detector == 'MIRI' and region == 'red' and mode == 'reference' and species == 'DMS'")
    assert len(red) == 13 and (red.coef / red.se).max() < 1


if __name__ == "__main__":
    wise()
    fading()
    other_bands()
    c48()
    other_sources()
