"""Gaia DR4 epoch photometry for the single, preselected line excursion."""

import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import linprog

from sources import GAIA, GAIA_QUERY, SOURCE_ID, download, phase

EVENT = 86606652394759337
NEIGHBOR = 1005873579719940736
BAD = sum(1 << j for j in [1, 3, 5, 8])
BANDS = ["g", "bp", "rp"]


def load(sid, ccd):
    q = GAIA_QUERY.copy()
    q["ID"] = str(sid)
    q["RETRIEVAL_TYPE"] = "EPOCH_PHOTOMETRY_CCD" if ccd else "EPOCH_PHOTOMETRY"
    file = download(f"{sid}_{q['RETRIEVAL_TYPE']}.zip", GAIA, q)
    with zipfile.ZipFile(file) as z:
        assert len(z.namelist()) == 1
        with fits.open(io.BytesIO(z.read(z.namelist()[0]))) as f:
            d = f[1].data
            assert np.all(d["source_id"] == sid)
            print(sid, q["RETRIEVAL_TYPE"], len(d), d.names, flush=True)
            return {
                k: np.stack(d[k]).astype(d[k].dtype.newbyteorder("="))
                if d[k].dtype != object
                else np.stack(d[k])
                for k in d.names
                if k != "ccd_proc_geom"
            }


def good(x):
    return np.isfinite(x) & (x > 0)


def table(sid):
    d = load(sid, False)
    cf = load(sid, True)
    key = d["transit_id"]
    assert len(key) == len(np.unique(key))
    rows = {k: j for j, k in enumerate(cf["transit_id"])}
    assert len(rows) == len(cf["transit_id"])
    pos = np.array([rows.get(k, -1) for k in key])
    af = cf["af_flux"][pos].astype(float)
    aferr = cf["af_flux_error"][pos].astype(float)
    at = cf["af_obs_time"][pos].astype(float)
    af[pos < 0] = np.nan
    f = np.array([d[k + "_flux"] for k in BANDS]).T.astype(float)
    err = np.array([d[k + "_flux_error"] for k in BANDS]).T.astype(float)
    phot = d["phot_ccd_proc_flags"].astype(int)
    okaf = good(af) & good(aferr) & ((phot[:, 1:10] & BAD) == 0)
    ok = good(f).all(axis=1) & good(err).all(axis=1) & np.isfinite(d["g_obs_time"])
    ok &= (d["transit_acq_flags"] & 15) == 0
    ok &= ((phot[:, 10:12] & BAD) == 0).all(axis=1) & (okaf.sum(axis=1) >= 5)
    frame = pd.DataFrame(
        {
            "transit_id": key,
            "eligible": ok,
            "af_count": okaf.sum(axis=1),
            "g_tcb": d["g_obs_time"],
            "g": f[:, 0],
            "bp": f[:, 1],
            "rp": f[:, 2],
        }
    )
    for k in BANDS:
        frame[k + "_err"] = d[k + "_flux_error"]
        frame[k + "_tcb"] = d[k + "_obs_time"]
    frame["bjd_tdb"] = Time(
        np.ma.masked_invalid(frame.g_tcb.to_numpy() + 2455197.5),
        scale="tcb",
        format="jd",
    ).tdb.jd
    frame["phase"] = phase(frame.bjd_tdb)
    return frame, af, at, okaf, d, cf, pos


def lad(x, y):
    # Minimize sum of absolute residuals by linear programming.
    n, k = x.shape
    m = np.eye(n)
    ans = linprog(
        np.r_[np.zeros(k), np.ones(2 * n)],
        A_eq=np.column_stack([x, m, -m]),
        b_eq=y,
        bounds=[(None, None)] * k + [(0, None)] * (2 * n),
        method="highs",
    )
    if not ans.success:
        raise ValueError(ans.message)
    return ans.x[:k]


def robust(v):
    center = np.median(v, axis=0)
    scale = 1.4826 * np.median(np.abs(v - center), axis=0)
    if np.any(scale <= 0):
        raise ValueError("Degenerate control scatter")
    return (v - center) / scale, center, scale


def models(frame, is_target):
    ok = frame.eligible.to_numpy()
    print("Eligible", ok.sum(), "of", len(ok))
    t = frame.bjd_tdb.to_numpy()
    vals = frame[BANDS].to_numpy()
    log = np.log(np.where(good(vals), vals, np.nan))
    log = np.column_stack([log, log[:, 1] - log[:, 2]])
    theta = 2 * np.pi * frame.phase.to_numpy()
    x = np.column_stack(
        [
            np.ones(len(t)),
            np.cos(theta),
            np.sin(theta),
            np.cos(2 * theta),
            np.sin(2 * theta),
        ]
    )
    if is_target:
        pred = np.full_like(log, np.nan)
        for i in np.flatnonzero(ok | (frame.transit_id == EVENT).to_numpy()):
            use = ok & (np.abs(t - t[i]) > 1)
            for k in range(log.shape[1]):
                pred[i, k] = x[i] @ lad(x[use], log[use, k])
        frac = np.expm1(log - pred)
        _, mid, scale = robust(frac[ok])
        z = (frac - mid) / scale
    else:
        pred = np.broadcast_to(np.median(log[ok], axis=0), log.shape)
        frac = np.expm1(log - pred)
        _, mid, scale = robust(log[ok])
        z = (log - mid) / scale
    frame["pred_g"] = np.exp(pred[:, 0])
    for j, k in enumerate(BANDS + ["colour"]):
        frame[k + "_fraction"] = frac[:, j]
        frame[k + "_scaled"] = z[:, j]
    frame["score"] = np.minimum(z[:, 0], z[:, 3])
    return frame


def audit(frame, i, aux, rv_date):
    af, at, _okaf, d, cf, pos = aux
    print(frame.iloc[i].to_string())
    for k in d:
        if "flag" in k:
            print("Epoch", k, d[k][i])
    for k in cf:
        if "flag" in k and pos[i] >= 0:
            print("CCD", k, cf[k][pos[i]])
    rv_tcb = Time(rv_date, format="jd", scale="tdb").tcb.jd - 2455197.5
    for b in BANDS:
        print("Seconds from RVS", b, (frame[b + "_tcb"].iat[i] - rv_tcb) * 86400)
    print(
        "AF relative to expected in %",
        np.round(100 * (af[i] / frame.pred_g.iat[i] - 1), 3),
    )
    print("AF seconds from RVS", np.round((at[i] - rv_tcb) * 86400, 2))

    return {
        "transit_id": str(frame.transit_id.iat[i]),
        "epoch": {k: d[k][i].tolist() for k in d if "flag" in k},
        "ccd": {k: cf[k][pos[i]].tolist() for k in cf if "flag" in k and pos[i] >= 0},
        "seconds_from_rvs": {
            k: round(float((frame[k + "_tcb"].iat[i] - rv_tcb) * 86400), 5)
            for k in BANDS
        },
    }


def main():
    obs, *aux = table(SOURCE_ID)
    obs = models(obs, True)
    af, at, okaf, d, cf, pos = aux
    rv = pd.read_csv("epochs.csv")
    date = rv.loc[rv.transit_id == EVENT, "bjd_tdb"].item()
    i = np.flatnonzero(obs.transit_id == EVENT).item()
    obs["rvs"] = obs.transit_id.isin(rv.transit_id)
    obs["af_above"] = ((af > obs.pred_g.to_numpy()[:, None]) & okaf).sum(axis=1)
    selected = audit(obs, i, aux, date)
    event = obs.iloc[i]
    for values in [obs.eligible, obs.eligible & obs.rvs]:
        better = (values & (obs.score >= event.score)).sum()
        print("Upper rank", better, "/", values.sum())
    eligible = obs[obs.eligible]
    rank = (eligible.score >= event.score).sum()
    primary = (
        event.eligible
        and len(eligible) >= 40
        and event.score > 3
        and event.g_fraction > 0
        and event.colour_fraction > 0
        and rank / len(eligible) <= 0.05
        and event.af_above >= 5
    )
    print("Meets primary target criteria", primary)
    export = (
        ["transit_id", "bjd_tdb", "phase", "eligible", "rvs", "af_count", "af_above"]
        + [
            k + suffix
            for k in BANDS + ["colour"]
            for suffix in ["_fraction", "_scaled"]
        ]
        + ["score"]
    )
    obs[export].sort_values("bjd_tdb").to_csv(
        "photometry.csv", index=False, float_format="%.11f"
    )
    rv_tcb = Time(date, format="jd", scale="tdb").tcb.jd - 2455197.5
    pd.DataFrame(
        {
            "af": np.arange(1, 10),
            "time_from_rvs_s": (at[i] - rv_tcb) * 86400,
            "accepted": okaf[i],
            "contrast": af[i] / event.pred_g - 1,
            "relative_error": cf["af_flux_error"][pos[i]] / event.pred_g,
            "phot_flag": d["phot_ccd_proc_flags"][i, 1:10],
        }
    ).to_csv("event_af.csv", index=False, float_format="%.8g")
    other, *extra = table(NEIGHBOR)
    other = models(other, False)
    k = np.abs(other.bjd_tdb - event.bjd_tdb).idxmin()
    print(
        "Neighbour separation in seconds",
        86400 * (other.bjd_tdb.iat[k] - event.bjd_tdb),
    )
    check = audit(other, k, extra, date)
    Path("event_flags.json").write_text(
        json.dumps({"target": selected, "neighbor": check}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(
        "Contemporaneous comparison star meets warning condition",
        abs(other.bjd_tdb.iat[k] - event.bjd_tdb) * 86400 <= 120
        and other.eligible.iat[k]
        and max(other.g_scaled.iat[k], other.colour_scaled.iat[k]) >= 3,
    )

    other[
        [
            "transit_id",
            "bjd_tdb",
            "eligible",
            "g_fraction",
            "g_scaled",
            "colour_fraction",
            "colour_scaled",
        ]
    ].sort_values("bjd_tdb").to_csv("neighbor.csv", index=False, float_format="%.11f")


if __name__ == "__main__":
    main()
