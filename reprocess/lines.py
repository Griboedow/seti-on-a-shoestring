"""Read verified ESO spectra, audit the wavelength frames and apply spectral_plan.md."""

import hashlib

import numpy as np
import pandas as pd
from astropy.io import fits

from line_tools import LITHIUM, C, li_reference, optical_scale, spectral_indices
from measure import ROOT, save
from retrieve_eso import FOLDER

FOCUS = 55922


def read_product(archive_id, sha256):
    path = FOLDER / (archive_id.replace(":", "_") + ".fits")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha256
    return fits.open(path, memmap=False)


def register(row):
    with (
        read_product(row.science, row.science_sha256) as science,
        read_product(row.sky, row.sky_sha256) as sky,
    ):
        h = science[0].header
        hl = sky[0].header
        assert h["SPECSYS"] == "HELIOCEN"
        assert abs(hl["MJD-OBS"] - h["MJD-OBS"]) < 1.0e-6
        assert abs(h["MJD-OBS"] - row.t_min) < 1.0e-6
        assert hl["CTYPE2"] == "AWAV" and hl["CUNIT2"] == "nm"
        assert science[1].columns["WAVE"].unit == "nm"
        w = np.asarray(science[1].data["WAVE"][0], float) * 10
        f = np.asarray(science[1].data["FLUX_REDUCED"][0], float)
        err = np.asarray(science[1].data["ERR_REDUCED"][0], float)
        fibres = sky[0].data.astype(float)
        assert np.all(sky[1].data["TYPE"] == "S")
        topo = (
            hl["CRVAL2"] + (np.arange(len(fibres)) + 1 - hl["CRPIX2"]) * hl["CDELT2"]
        ) * 10
        # The supplied heliocentric grid includes both the topocentric to
        # geocentric step and the geocentric to heliocentric step. Check on disk.
        v = h["HELICORR"] + h["GEOCORR"]
        aligned = topo * np.sqrt((1 + v / C) / (1 - v / C))
        delta = np.max(np.abs(w - aligned))
        assert delta < 0.001
        interp = np.array([np.interp(w, aligned, x) for x in fibres.T])
        sky_med = np.nanmedian(interp, axis=0)
        valid = np.isfinite(f) & np.isfinite(err) & (err > 0) & np.isfinite(sky_med)
        band = ((w > 6537) & (w < 6545)) | ((w > 6589) & (w < 6597))
        info = {
            "n_sky": len(interp),
            "grid_error_angstrom": delta,
            "velocity_grid_kms": v,
            "sky_share": np.median(sky_med[band]) / np.median(f[band]),
            "snr_cont": np.median((f[band] - sky_med[band]) / err[band]),
        }
        return w, f, sky_med, valid, info


def corrected(raw, scale):
    return [(w, f - scale * bg, valid) for w, f, bg, valid, _ in raw]


def assess(dates, raw, factor, scale=1.0, shift=0.0):
    spectra = corrected(raw, scale)
    results = [spectral_indices(x, factor, shift) for x in spectra]
    stats = pd.DataFrame([x[0] for x in results])
    frame = pd.concat([dates, stats], axis=1)
    frame["proxy"] = frame.wing * frame.corot
    daily = frame.groupby("utc_day", as_index=False)[
        ["blue", "red", "wing", "he", "li", "proxy", "corot"]
    ].median()
    focus = daily[daily.utc_day == FOCUS].iloc[0]
    row = {
        "sky_scale": scale,
        "center_offset_kms": shift,
        "common_Li_A": factor * LITHIUM,
    }
    for key in ["wing", "blue", "red", "proxy", "he", "li"]:
        row[key] = focus[key]
        row[key + "_rank"] = (
            int((daily[key] >= focus[key]).sum()) if np.isfinite(focus[key]) else None
        )
        row["n_" + key] = int(daily[key].notna().sum())
    row["strong"] = bool(
        row["n_wing"] >= 15
        and row["n_proxy"] >= 5
        and row["wing"] > 0
        and np.isfinite(row["proxy"])
        and row["wing_rank"] <= 2
        and row["proxy_rank"] == 1
    )
    return row, frame, daily, [x[1] for x in results]


def analyze():
    dates = pd.read_csv(ROOT / "spectral_times.csv")
    ids = pd.read_csv(ROOT / "eso_products.csv")
    table = dates.merge(ids, left_on="archive_id", right_on="science", validate="1:1")
    assert len(table) == 21
    raw = [register(row) for row in table.itertuples()]
    optical, clock, phot = optical_scale(table)
    meta = pd.concat(
        [
            table[["archive_id", "utc_day", "hmid"]],
            pd.DataFrame([x[-1] for x in raw]),
            optical,
        ],
        axis=1,
    )
    factor = li_reference(corrected(raw, 1.0))
    primary, frame, daily, profiles = assess(meta, raw, factor)
    checks = [primary]
    checks.extend(assess(meta, raw, factor, scale=s)[0] for s in [0.0, 0.5, 2.0])
    checks.extend(assess(meta, raw, factor, shift=v)[0] for v in [-20.0, 20.0])
    print("Line center scale", factor, "Li", LITHIUM * factor)
    print("Science/sky grid agreement, max angstrom", frame.grid_error_angstrom.max())
    print(daily.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(
        pd.DataFrame(checks).to_string(index=False, float_format=lambda x: f"{x:.4f}")
    )
    save(frame, "line_exposures.csv")
    save(daily, "line_nights.csv")
    save(pd.DataFrame(checks), "line_checks.csv")
    return profiles, frame, daily, factor, raw, clock, phot


if __name__ == "__main__":
    analyze()
