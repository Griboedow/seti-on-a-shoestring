"""Forward-model native Gaia DR4 RP epoch spectra at the preselected transit."""

import hashlib
import io
import os
import zipfile
from importlib.metadata import version

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from calibration import FILE, H5_SHA
from flare import EVENT, lad, robust
from sources import GAIA, GAIA_QUERY, SOURCE_ID, download, phase

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "1")
W0 = 656.461
LINES = np.array([W0 - 20, W0, W0 + 20])


def files(sid):
    for name, key in [
        ("xp_epochs.zip", "EPOCH_SPECTRUM_XP"),
        ("xp_mean.zip", "MEAN_SPECTRUM_XP"),
    ]:
        q = GAIA_QUERY.copy()
        q["RETRIEVAL_TYPE"] = key
        if sid != SOURCE_ID:
            q["ID"] = str(sid)
            name = name.replace("xp_", f"xp_{sid}_")
        yield download(name, GAIA, q)


def rawfile(file):
    with zipfile.ZipFile(file) as z:
        raw = z.read(z.namelist()[0])
    print("FITS SHA256", hashlib.sha256(raw).hexdigest())
    return fits.open(io.BytesIO(raw))


def models():
    from gaiaxpy import simulate

    wave = np.arange(580.0, 1200.01, 0.2)
    flat = np.full_like(wave, 1e-15)
    spectra = [flat]
    for c in LINES:
        spectra.append(flat * (1 + np.exp(-0.5 * (wave - c) ** 2) / np.sqrt(2 * np.pi)))
    inputs = pd.DataFrame({"source_id": np.arange(len(spectra)), "flux": spectra})
    simulated, _ = simulate(inputs, wave, band="rp", save_file=False, disable_info=True)
    coef = np.stack(simulated.sort_values("source_id").rp_coefficients)
    return coef[0], coef[1:] - coef[0]


def observations(sid=SOURCE_ID):
    from gaiaxpy.xp_epoch_spectra import (
        evaluate_aij,
        evaluate_design,
        load_calibration_libraries,
    )

    assert version("gaiaxpy") == "3.0.0"
    if not FILE.exists():
        raise FileNotFoundError(
            "Run calibration.py to download the DR4 PhotPipe calibration library."
        )
    with FILE.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == H5_SHA
    file, mean = files(sid)
    with rawfile(mean) as h:
        d = h[1].data
        assert d["source_id"][0] == sid
        coeff = d["rp_coefficients"][0].astype(float)
        print(
            "Mean basis",
            d["rp_basis_function_id"][0],
            "coefficients",
            len(coeff),
            "relevant",
            d["rp_n_relevant_bases"][0],
        )
    libs = load_calibration_libraries(FILE)
    try:
        table = evaluate_aij(
            file, libs, full=True, disable_info=True, recover_non_nominal=False
        )
        table = evaluate_design(table, disable_info=True)
    finally:
        for lib in libs.values():
            lib.close()
    # The GaiaXPy FITS reader represents an empty variable-length mask as
    # a scalar NaN. Restore native arrays by transit ID, including empty masks.
    with rawfile(file) as h:
        d = h[1].data
        byid = {int(k): i for i, k in enumerate(d["transit_id"])}
        assert set(table.transit_id) == set(byid)
        for key in ["rp_masked_samples", "rp_flux", "rp_flux_error"]:
            table[key] = [d[key][byid[int(k)]].copy() for k in table.transit_id]
    print(
        "Nominal RP solutions",
        sum(a is not None for a in table.rp_a_ij),
        "of",
        len(table),
    )
    return coeff, table


def extract(
    row, mean, flat, lines, control, inspect=False, derivative=None, synthetic=None
):
    """Fit one transit in native RP samples. Never invert the response matrix."""
    a = row.rp_a_ij @ row.rp_design
    model = a @ mean
    uniform = a @ flat
    h = a @ lines[control]
    y = np.asarray(row.rp_flux, dtype=float)
    err = np.asarray(row.rp_flux_error, dtype=float)
    masked = np.asarray(row.rp_masked_samples, dtype=int)
    k = np.argmax(h)
    u = np.arange(len(y)) - k
    good = (
        np.isfinite(y)
        & np.isfinite(err)
        & (err > 0)
        & np.isfinite(model)
        & (abs(u) <= 8)
    )
    good[masked] = False
    core = abs(u) <= 2
    if np.sum(good) < 11 or np.sum(good & core) < 5:
        return None, None
    ratio = np.median(model[core] / uniform[core])
    x = u / 8.0
    if derivative is None:
        derivative = np.gradient(model)
    if synthetic is not None:
        y = synthetic
    b = np.column_stack([model, x * model, x * x * model, derivative, h * ratio])

    def solve(vals):
        fit = np.linalg.lstsq(
            b[good] / err[good, None], vals[good] / err[good], rcond=None
        )[0]
        return fit, fit[-1] / fit[0]

    fit, ew = solve(y)
    if not (fit[0] > 0 and ratio > 0):
        raise ValueError("Non-positive fitted continuum")
    signal = fit[0] * h * ratio
    _, alt = solve(y + 0.5 * signal)
    _, shift = solve(y + 0.02 * fit[0] * b[:, 3])
    _, broad = solve(y + 0.015 * fit[0] * b[:, 2])
    chi = np.sum(((y[good] - (b @ fit)[good]) / err[good]) ** 2) / (
        good.sum() - len(fit)
    )
    result = {
        "width_nm": ew,
        "center_bin": int(k),
        "chi2_dof": chi,
        "used": int(good.sum()),
        "scale": fit[0],
        "center_shift_bins": fit[3] / fit[0],
        "fraction_per_nm": np.max(h * ratio / model[core].mean()),
        "recovered_nm": alt - ew,
        "shift_bias": shift - ew,
        "broad_bias": broad - ew,
    }
    curve = None
    if inspect:
        # Save only the local contrast and the fitted line response.
        cont = b[:, :4] @ fit[:4]
        curve = pd.DataFrame(
            {
                "sample_offset": u[good],
                "residual_fraction": (y[good] - cont[good]) / cont[good],
                "nominal_error_fraction": err[good] / cont[good],
                "line_fit_fraction": (signal * ew)[good] / cont[good],
                "template_1nm": signal[good] / cont[good],
            }
        )
    return result, curve


def phase_model(t):
    angle = 2 * np.pi * phase(t)
    return np.column_stack(
        [
            np.ones(len(t)),
            np.cos(angle),
            np.sin(angle),
            np.cos(2 * angle),
            np.sin(2 * angle),
        ]
    )


def assess(df):
    t = df.bjd_tdb.to_numpy()
    x = phase_model(t)
    y = df.width_nm.to_numpy()
    pred = np.empty(len(y))
    for j in range(len(y)):
        use = abs(t - t[j]) > 1
        pred[j] = x[j] @ lad(x[use], y[use])
    diff = y - pred
    z, _mid, scatter = robust(diff)
    df["baseline_nm"] = pred
    df["residual_nm"] = diff
    df["robust_scale_nm"] = scatter
    df["standardized"] = z
    df["upper_rank"] = df.standardized.rank(method="max", ascending=False).astype(int)
    return df


def summary(df):
    primary = df[df.line_nm == W0]
    print("RP H-alpha sample", len(primary), "of which RVS", primary.rvs.sum())
    selected = df[df.transit_id == EVENT].sort_values("line_nm")
    print(selected.round(5).to_string(index=False))
    if len(selected) == 3:
        event = selected.iloc[1]
        print(
            "RVS matched upper rank",
            sum(primary.rvs & (primary.standardized >= event.standardized)),
        )
        success = (
            len(primary) >= 40
            and event.residual_nm > 0
            and event.standardized > 3
            and event.upper_rank / len(primary) <= 0.05
            and event.standardized
            > max(selected.iloc[0].standardized, selected.iloc[2].standardized)
        )
        print("Meets the follow-up criterion", success)
    else:
        print("Incomplete controls or missing event. No strong interpretation.")
    print(
        "Median sample scatter in nm",
        primary.robust_scale_nm.median(),
        "injected width, min/max",
        primary.recovered_nm.min(),
        primary.recovered_nm.max(),
    )
    print(
        "Maximum leakage for pure derivative / continuum controls",
        primary.shift_bias.abs().max(),
        primary.broad_bias.abs().max(),
    )
    for remove in [False, True]:
        sub = primary[primary.transit_id != EVENT] if remove else primary
        fit = lad(phase_model(sub.bjd_tdb.to_numpy()), sub.width_nm.to_numpy())
        angle = 2 * np.pi * 0.95
        print(
            "Remove event?",
            remove,
            "LAD cosine in phase with IR",
            fit[1] * np.cos(angle) + fit[2] * np.sin(angle),
        )


def main():
    mean, table = observations()
    flat, lines = models()
    phot = pd.read_csv("photometry.csv").set_index("transit_id")
    all_results = []
    for j, center in enumerate(LINES):
        rows = []
        for row in table.itertuples(index=False):
            sid = int(row.transit_id)
            if row.rp_a_ij is None or not phot.loc[sid, "eligible"]:
                continue
            result, curve = extract(
                row, mean, flat, lines, j, inspect=sid == EVENT and j == 1
            )
            if result is None:
                continue
            t = Time(
                2455197.5 + float(row.rp_obs_time), format="jd", scale="tcb"
            ).tdb.jd
            rows.append(
                dict(
                    transit_id=sid,
                    line_nm=center,
                    bjd_tdb=t,
                    phase=phase(t),
                    rvs=phot.loc[sid, "rvs"],
                    **result,
                )
            )
            if curve is not None:
                curve.to_csv("xp_event.csv", index=False, float_format="%.9g")
        one = assess(pd.DataFrame(rows).sort_values("bjd_tdb"))
        print("Usable", center, len(one))
        all_results.append(one)
    df = pd.concat(all_results, ignore_index=True)
    summary(df)
    df.to_csv("xp_lines.csv", index=False, float_format="%.11f")


if __name__ == "__main__":
    main()
