"""Fold TESS light curves at the spectroscopic period, accounting for long trends."""

import numpy as np
import pandas as pd
from astropy.io import fits

from orbit import F, harmonics, phase, phase_err, polar
from retrieve import ROOT, SCRATCH, TIC


def project(t, y, block, keep):
    n = np.bincount(block, weights=keep)
    denom = np.maximum(n, 1)

    def mean(x):
        return np.bincount(block, weights=keep * x) / denom

    tc = t - mean(t)[block]
    var = np.bincount(block, weights=keep * tc**2)
    if y.ndim == 1:
        y = y[:, None]
    return np.column_stack(
        [
            v
            - mean(v)[block]
            - tc
            * (np.bincount(block, weights=keep * v * tc) / np.maximum(var, 1.0e-10))[
                block
            ]
            for v in y.T
        ]
    )


def optical(t, flux, sector, col, crowd):
    keep = np.ones(len(t), dtype=bool)
    y = flux / np.median(flux) - 1
    block = np.floor((t - t.min()) / 2).astype(int)
    # A two-day line and intercept are nuisance parameters in every model.
    X = harmonics(t, F, 2)
    for it in range(5):
        d = project(t, np.column_stack([y, X]), block, keep)
        v = d[:, 0]
        Z = d[:, 1:]
        b = np.linalg.lstsq(Z[keep], v[keep], rcond=None)[0]
        resid = v - Z @ b
        scale = 1.4826 * np.median(abs(resid[keep] - np.median(resid[keep])))
        if it < 4:
            keep = (abs(resid) < 4 * scale) & (
                np.bincount(block, weights=keep)[block] > 300
            )
    # Resample whole two-day intervals. Flare rejection is held fixed.
    rng = np.random.default_rng(81517 + sector)
    mats = []
    rhs = []
    for i in np.unique(block[keep]):
        ok = keep & (block == i)
        mats.append(Z[ok].T @ Z[ok])
        rhs.append(Z[ok].T @ v[ok])
    index = rng.integers(len(mats), size=(1999, len(mats)))
    samples = np.linalg.solve(
        np.asarray(mats)[index].sum(axis=1),
        np.asarray(rhs)[index].sum(axis=1)[:, :, None],
    )[:, :, 0]
    out = {
        "sector": sector,
        "product": col,
        "good": len(t),
        "used": keep.sum(),
        "crowding": crowd,
        "start_bjd": t.min(),
        "end_bjd": t.max(),
        "phase_sigma": phase_err(t).max(),
        "scatter": scale,
    }
    for h in (1, 2):
        amp, peak = polar(*b[2 * h - 2 : 2 * h])
        val, ph = polar(*samples[:, 2 * h - 2 : 2 * h].T)
        out.update(
            {
                f"amp{h}": amp,
                f"peak{h}": peak / h,
                f"se_amp{h}": val.std(),
                f"se_peak{h}": ((ph - peak + 0.5) % 1 - 0.5).std() / h,
                f"cos{h}": b[2 * h - 2],
                f"sin{h}": b[2 * h - 1],
            }
        )
    for f, k in (
        (F, "orbit"),
        (F - 1, "minus"),
        (F + 1, "plus"),
        (1, "daily"),
        (1 / 0.066155 - F, "scan_minus"),
        (1 / 0.066155 + F, "scan_plus"),
    ):
        A = project(t, harmonics(t, f, 2), block, keep)[keep]
        beta = np.linalg.lstsq(A, v[keep], rcond=None)[0]
        out[k + "_r2"] = 1 - np.sum((v[keep] - A @ beta) ** 2) / np.sum(v[keep] ** 2)
    # The observed detrended flux retains the fitted harmonics and residuals.
    vclean = resid + X @ b
    folded = (
        pd.DataFrame(
            {"bin": np.floor(phase(t[keep]) * 60).astype(int), "flux": vclean[keep]}
        )
        .groupby("bin")
        .flux.agg(["median", "size", "std"])
        .reset_index()
    )
    folded["sector"] = sector
    folded["product"] = col
    return out, folded


def main():
    stats = []
    bins = []
    for f in sorted(SCRATCH.glob("*-s_lc.fits")):
        with fits.open(f, memmap=False) as ff:
            a = ff[0].header
            b = ff[1].header
            lc = ff[1].data
            assert a["TICID"] == TIC and b["TIMESYS"] == "TDB"
            time = lc["TIME"].astype(float) + b["BJDREFI"] + b.get("BJDREFF", 0.0)
            mask = (
                (lc["QUALITY"] == 0)
                & np.isfinite(time)
                & np.isfinite(lc["SAP_FLUX"])
                & np.isfinite(lc["PDCSAP_FLUX"])
            )
            for col in ("SAP", "PDCSAP"):
                out, folded = optical(
                    time[mask],
                    lc[col + "_FLUX"][mask].astype(float),
                    a["SECTOR"],
                    col,
                    b["CROWDSAP"],
                )
                stats.append(out)
                bins.append(folded)
    pd.DataFrame(stats).to_csv(ROOT / "optical.csv", index=False, float_format="%.12g")
    pd.concat(bins).to_csv(ROOT / "folded.csv", index=False, float_format="%.9g")
    print(
        pd.DataFrame(stats)[
            [
                "sector",
                "product",
                "used",
                "amp1",
                "peak1",
                "amp2",
                "peak2",
                "orbit_r2",
                "minus_r2",
                "plus_r2",
                "daily_r2",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
