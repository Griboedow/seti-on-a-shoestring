"""Fit two one-parameter spectra on DR1, then score untouched QR3 and simultaneous color."""

import hashlib
import json
import sys
import time
import xml.etree.ElementTree as ET
from datetime import UTC, datetime

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import minimize_scalar

from acquire import file_for
from extract import one
from forecast import ROOT, SCR, get, trend
from score import CAL, STARS, WINDOWS, prepare


def ks_fractions():
    ks = ROOT.parent / "ring" / "cache" / "Ks.xml"
    if not ks.exists():
        ks = get(
            "Ks.xml",
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks",
        )
    assert (
        hashlib.sha256(ks.read_bytes()).hexdigest()
        == "ac4009af55a5dabbebfc04a40440075d41c36aceb78da3f240a314b8998ec7ac"
    )
    xml = ET.parse(ks)
    assert xml.find('.//{*}PARAM[@name="DetectorType"]').attrib["value"] == "1"
    lam, rsr = np.array(
        [[float(e.text) for e in row] for row in xml.findall(".//{*}TR")]
    ).T
    v = ROOT.parent / "companion" / "data" / "alpha_lyr_stis_011.fits"
    if not v.exists():
        v = SCR / v.name
    vega = fits.getdata(v, 1)
    f = np.interp(
        lam,
        vega["WAVELENGTH"],
        vega["FLUX"] * vega["WAVELENGTH"] ** 2 / 2.99792458e18 * 1.0e26,
    )
    norm = np.trapezoid(f * rsr / lam, lam) * sum(
        10 ** (-0.4 * STARS.k_m[k]) for k in ("target", "neighbor")
    )
    return {
        t: np.trapezoid(trend(lam / 1.0e4, t, CAL) * rsr / lam, lam) / norm
        for t in (301.7, 346.4, 1000.0)
    }


KS = ks_fractions()
PARAMS = {"scale": (-0.3, 0.3), "two_temperatures": (0.0, 1.0)}


def mix(kind, k):
    return {346.4: 1.0} if kind == "scale" else {301.7: 1.0 - k, 1000.0: k}


def available(df):
    return {
        band: df.loc[df.use & (df.det == det) & df.wave.between(lo, hi)]
        for band, (det, lo, hi) in WINDOWS.items()
        if band != "edge"
    }


def components(v, kind):
    # A and B are the predicted extra flux at coefficients zero and one.
    waves = v.wave.to_numpy()
    base = v.expected.to_numpy()
    flux = []
    for a in (0.0, 1.0):
        pred = sum(
            weight * (trend(waves, temp, CAL) - KS[temp] * base)
            for temp, weight in mix(kind, a).items()
        )
        if kind == "scale":
            pred += a * base
        flux.append(pred)
    return flux[0], flux[1] - flux[0]


def estimate(train):
    samples = available(train)
    out = []
    for kind, bounds in PARAMS.items():
        terms = []
        for v in samples.values():
            assert len(v) > 0
            x, y = components(v, kind)
            terms.append((v.excess.to_numpy() - x, y))

        def objective(k, terms=terms):
            return np.mean([np.median(r - k * y) ** 2 for r, y in terms])

        fit = minimize_scalar(
            objective, bounds=bounds, method="bounded", options={"xatol": 1.0e-10}
        )
        assert fit.success
        out.append(
            {
                "model": kind,
                "coefficient": fit.x,
                "rmse_mJy": np.sqrt(fit.fun),
                "Ks_thermal_fraction": sum(
                    w * KS[t] for t, w in mix(kind, fit.x).items()
                ),
                "n_D4": len(samples["D4"]),
                "n_D5": len(samples["D5"]),
                "n_D6": len(samples["D6"]),
            }
        )
    return pd.DataFrame(out)


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def lock():
    q = pd.read_csv(ROOT / "selection.csv").query("release=='dr1'")
    while not all(file_for(r.key).exists() for r in q.itertuples()):
        if "--wait" not in sys.argv:
            raise RuntimeError("Missing DR1 cutouts")
        time.sleep(45)
    v = pd.DataFrame([one(r) for r in q.itertuples()])
    v.to_csv(
        SCR / "train_dr1.csv", index=False, float_format="%.10g", lineterminator="\n"
    )
    fit = estimate(prepare(pd.read_csv(SCR / "train_dr1.csv")))
    print(fit.to_string(index=False), flush=True)
    file = ROOT / "continuum_fit.csv"
    if file.exists():
        assert np.allclose(pd.read_csv(file).coefficient, fit.coefficient, atol=0.0001)
        return
    fit.to_csv(file, index=False, float_format="%.10g", lineterminator="\n")
    log = {
        "time_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "sample": "dr1",
        "count": len(v),
        "fit_sha256": digest(file),
        "plan_sha256": digest(ROOT / "continuum_plan.md"),
        "script_sha256": digest(ROOT / "continuum.py"),
    }
    (ROOT / "continuum_lock.json").write_text(json.dumps(log, indent=2) + "\n")


def evaluate():
    fit = pd.read_csv(ROOT / "continuum_fit.csv")
    record = json.loads((ROOT / "continuum_lock.json").read_text())
    assert record["fit_sha256"] == digest(ROOT / "continuum_fit.csv")
    df = prepare(pd.read_csv(ROOT / "photometry.csv"))
    data = []
    for rel, g in df.groupby("release"):
        for band, v in available(g).items():
            for f in fit.itertuples():
                start, slope = components(v, f.model)
                pred = start + f.coefficient * slope
                obs = v.excess.to_numpy()
                data.append(
                    {
                        "release": rel,
                        "band": band,
                        "model": f.model,
                        "n": len(v),
                        "observed_mJy": np.median(obs),
                        "predicted_mJy": np.median(pred),
                        "residual_mJy": np.median(obs - pred),
                    }
                )
    p = pd.DataFrame(data)
    p.to_csv(
        ROOT / "continuum_test.csv",
        index=False,
        float_format="%.9g",
        lineterminator="\n",
    )
    print(p.round(4).to_string(index=False))
    print(
        "Mean absolute median residual",
        p.groupby(["release", "model"]).residual_mJy.apply(lambda r: r.abs().mean()),
    )
    x = pd.read_csv(ROOT / "simultaneous.csv")
    x = x[x.use_twin].copy()
    a = df.set_index("key").loc[x.key_6].reset_index(drop=True)
    b = (
        pd.read_csv(ROOT / "d3_photometry.csv")
        .set_index("key")
        .loc[x.key_3]
        .reset_index(drop=True)
    )
    ratio = (
        a.comparison.to_numpy()
        / (b.twin_total * (b.twin_wave / b.pair_wave) ** 2).to_numpy()
    )
    y = x[["key_6", "release", "twin_total_extra"]].copy()
    for f in fit.itertuples():
        pred = sum(
            w
            * (
                trend(x.pair_wave_6.to_numpy(), t, CAL)
                - ratio * trend(x.pair_wave_3.to_numpy(), t, CAL)
            )
            for t, w in mix(f.model, f.coefficient).items()
        )
        y[f.model] = pred
        print(
            f.model,
            "median absolute error with D3",
            np.median(abs(y.twin_total_extra - pred)),
        )
    y.to_csv(
        ROOT / "continuum_color.csv",
        index=False,
        float_format="%.9g",
        lineterminator="\n",
    )


if __name__ == "__main__":
    if "--lock" in sys.argv:
        lock()
    else:
        evaluate()
