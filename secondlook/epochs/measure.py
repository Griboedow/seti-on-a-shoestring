"""Count source-mean clipping on a pre-Gaia eclipse clock."""

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from catalog import HERE, ID, write

iers.conf.auto_download = False
AU_DAY = (u.au / c).to_value(u.day)
BANDS = ["g", "bp", "rp"]
WIDTH = 0.025


def deviation(phi):
    return abs(phi - np.rint(phi))


def prepare():
    stars = pd.read_csv(HERE / "sample.csv").merge(
        pd.read_csv(HERE / "clocks.csv"), on="star", validate="1:1", suffixes=("", "_ogle")
    )
    t = pd.read_csv(HERE / "epochs.csv.gz").merge(stars, on=ID, validate="m:1")
    usable = (t.g_n_obs >= 7) & np.isfinite(t.g_obs_time) & np.isfinite(t.g_flux) & (t.g_flux > 0)
    d = t[usable].copy()
    f = d[["af" + str(j) for j in range(1, 10)]].to_numpy(dtype=int, copy=True)
    # Row 4 has only eight astrometric detectors.
    f[((d.transit_id.to_numpy() >> 12) & 7) == 4, -1] = 0
    reject = ((f == 128).sum(axis=1) >= 7) & np.isin(f, [0, 128]).all(axis=1)
    pre = ((f & 64 != 0).sum(axis=1) >= 7) & ~(f & 128 != 0).any(axis=1)
    d["state"] = np.select(
        [reject, pre, (f == 0).all(axis=1)], ["rejected", "prefilter", "accepted"], "mixed"
    )
    print(len(t), "total", len(d), "usable", d.source_id.nunique(), "stars")
    print(d.state.value_counts())
    t = Time(d.g_obs_time.to_numpy() + 2455197.5, format="jd", scale="tcb")
    sky = SkyCoord(d.ra.values, d.dec.values, unit="deg").cartesian.xyz.value
    sun = get_body_barycentric("sun", t).xyz.to_value(u.au)
    d["hjd"] = t.utc.jd - (sky * sun).sum(axis=0) * AU_DAY
    for end in ("3", ""):
        d["phi" + (end or "4")] = ((d.hjd - d["t" + end]) / d["p" + end]) % 1.0
    for b in BANDS:
        raw = d[b + "_flux"]
        g = raw.where((raw > 0) & np.isfinite(raw))
        d[b] = g
        groups = g.groupby(d.source_id)
        d["q_" + b] = g / groups.transform("median").where(groups.transform("count") >= 15)
    d["color"] = d.q_bp.notna() & d.q_rp.notna() & d.q_g.notna()
    d["dip"] = d.q_g <= 0.8
    d["bright"] = d.q_g >= 1.2
    d["confirm"] = d.dip & (d.q_bp <= 0.9) & (d.q_rp <= 0.9)
    return d


def phase_stat(data, name, flag, clock):
    """Shuffle each star as a block. All its scan gaps and flag runs are preserved."""
    rng = np.random.default_rng(2817)
    n = 4096
    diffs = []
    shifts = np.zeros(n)
    details = []
    for i, g in data.groupby(ID):
        x = g.loc[g.state == flag, clock].to_numpy()
        y = g.loc[g.state == "accepted", clock].to_numpy()
        if not len(x) or len(y) < 20:
            continue
        xa = (deviation(x) <= WIDTH).sum()
        ya = (deviation(y) <= WIDTH).sum()
        delta = xa / len(x) - ya / len(y)
        diffs.append(delta)
        u = rng.random(n)
        shifts += (deviation(x[:, None] + u) <= WIDTH).mean(axis=0)
        shifts -= (deviation(y[:, None] + u) <= WIDTH).mean(axis=0)
        details.append(
            {
                "source_id": i,
                "flagged": len(x),
                "accepted": len(y),
                "primary_flagged": xa,
                "primary_accepted": ya,
                "rate_flagged": xa / len(x),
                "rate_accepted": ya / len(y),
                "diff": delta,
            }
        )
    if not diffs:
        return None, pd.DataFrame()
    m = len(diffs)
    shifts /= m
    v = pd.DataFrame(details)
    boot = rng.choice(diffs, size=(n, m)).mean(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    z = np.mean(diffs)
    return {
        "subset": name,
        "clock": clock,
        "flag": flag,
        "stars": m,
        "flagged": v.flagged.sum(),
        "primary_flagged": v.primary_flagged.sum(),
        "accepted": v.accepted.sum(),
        "primary_accepted": v.primary_accepted.sum(),
        "mean_flag": v.rate_flagged.mean(),
        "mean_accepted": v.rate_accepted.mean(),
        "contrast": z,
        "low": lo,
        "high": hi,
        "rotated_ge": (shifts >= z - 1e-12).sum(),
        "draws": n,
        "rotated99": np.quantile(shifts, 0.99),
    }, v


def window_counts(t, name, clock):
    rows = []
    phase = deviation(t[clock])
    for where, w in [
        ("primary", phase <= WIDTH),
        ("quarter", abs(phase - 0.25) <= WIDTH),
        ("all", phase >= 0),
    ]:
        for state, r in t[w].groupby("state"):
            rows.append(
                {
                    "subset": name,
                    "clock": clock,
                    "window": where,
                    "state": state,
                    "visits": len(r),
                    "stars": r.source_id.nunique(),
                    "g_measured": r.q_g.notna().sum(),
                    "dips": r.dip.sum(),
                    "bright": r.bright.sum(),
                    "colors": r.color.sum(),
                    "no_colors": (~r.color).sum(),
                    "color_dips": r.confirm.sum(),
                    "stars_confirmed": r[r.confirm].source_id.nunique(),
                }
            )
    return rows


def losses(t):
    stars = t[[ID, "star", "isolated"]].drop_duplicates().set_index(ID)
    for name, d in [
        ("total", t),
        ("primary", t[deviation(t.phi3) <= WIDTH]),
        ("dip", t[t.dip & (deviation(t.phi3) <= WIDTH)]),
        ("confirmed", t[t.confirm & (deviation(t.phi3) <= WIDTH)]),
    ]:
        c = d.groupby([ID, "state"]).size().unstack()
        for state in ("rejected", "accepted", "prefilter", "mixed"):
            stars[name + "_" + state] = (
                c.get(state, pd.Series(dtype=int)).reindex(stars.index).fillna(0).astype(int)
            )
        stars[name] = d.groupby(ID).size().reindex(stars.index, fill_value=0)
    stars["lost_all_flags"] = (stars.dip > 0) & (stars.dip_accepted == 0)
    stars["lost_only_128"] = (stars.dip > 0) & (stars.dip_rejected == stars.dip)
    return stars.reset_index()


def sensitivity(d):
    rng = np.random.default_rng(2818)
    rows = []
    for i, t in d.groupby(ID):
        phase = t.phi3.to_numpy()
        centers = rng.random(64)
        in_window = deviation(phase[None, :] - centers[:, None]) <= WIDTH
        flux = t[BANDS].to_numpy()
        valid = np.isfinite(flux).sum(axis=0) >= 15
        masks = {
            "all": np.ones(len(t), bool),
            "accepted": (t.state == "accepted").values,
            "rejected": (t.state == "rejected").values,
        }
        for label, sign in [("inject", -1), ("zero", 0), ("bright", 1)]:
            colors = np.zeros_like(in_window)
            if valid.all():
                sim = flux[None, :, :] * (1 + sign * in_window[:, :, None] * [0.40, 0.25, 0.25])
                med = np.nanmedian(sim, axis=1, keepdims=True)
                colors = ((sim / med) <= [0.8, 0.9, 0.9]).all(axis=2)
            for mask, keep in masks.items():
                usable = in_window & keep[None, :]
                rows.append(
                    {
                        "source_id": i,
                        "trial": label,
                        "subset": mask,
                        "valid": valid.all(),
                        "n": 64,
                        "sampled": usable.any(axis=1).sum(),
                        "detected": (usable & colors).any(axis=1).sum(),
                    }
                )
    return pd.DataFrame(rows)


def run():
    t = prepare()
    summary = []
    windows = []
    for label, q, flag, clock in [
        ("full", t, "rejected", "phi3"),
        ("isolated", t[t.isolated], "rejected", "phi3"),
        ("full", t, "prefilter", "phi3"),
        ("full", t, "rejected", "phi4"),
    ]:
        result, details = phase_stat(q, label, flag, clock)
        if result is None:
            continue
        summary.append(result)
        if label == "full" and flag == "rejected":
            windows.extend(window_counts(q, "all", clock))
            if clock == "phi3":
                write(details, "contrasts.csv")
        windows.extend(
            window_counts(q[q.source_id.isin(details.source_id)], label + "_" + flag, clock)
        )
    summary = pd.DataFrame(summary)
    windows = pd.DataFrame(windows)
    write(summary, "phase.csv")
    write(windows, "windows.csv")
    losses_table = losses(t)
    write(losses_table, "losses.csv")
    print(summary.to_string(index=False))
    print(windows.query("subset=='full_rejected' and clock=='phi3'").to_string(index=False))
    print("losses", losses_table[["lost_all_flags", "lost_only_128"]].sum())
    trials = sensitivity(t)
    write(trials, "trials.csv.gz")
    sums = trials.groupby(["trial", "subset"], as_index=False)[["n", "sampled", "detected"]].sum()
    print(sums.to_string(index=False))
    write(sums, "power.csv")


if __name__ == "__main__":
    run()
