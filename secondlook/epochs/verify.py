"""Offline cross-check from OGLE clocks, catalogue cones and raw Gaia columns."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
ID = "source_id"


def load(f):
    return pd.read_csv(ROOT / f)


def equal(x, y):
    np.testing.assert_allclose(x, y, atol=2e-8, rtol=1e-8)


def catalog():
    o = load("clocks.csv")
    assert len(o) == 513 and o.star.is_unique and (o.type == "NC").all()
    assert (
        o.i.between(14, 18.3) & o.v.between(14, 18.7) & o.p.between(1, 20) & (o.dep >= 0.6)
    ).all()
    assert (abs(o.p3 - o.p) < 0.001 * o.p).all() and (
        abs((o.t - o.t3 + 0.5 * o.p) % o.p - 0.5 * o.p) < 0.035 * o.p
    ).all()
    gaia = load("cones.csv.gz")
    loc = SkyCoord(o.ra.values, o.dec.values, unit=("hourangle", "deg"))
    sky = SkyCoord(gaia.ra.values, gaia.dec.values, unit="deg")
    distance = loc[:, None].separation(sky[None, :]).arcsec
    assert ((distance <= 3).sum(0) == 1).all()
    count = (distance <= 0.7).sum(1)
    j = distance.argmin(1)
    m = load("sample.csv")
    target = gaia.source_id.values[j[count == 1]]
    assert list(target) == list(m.source_id) and m.source_id.is_unique
    near = (distance <= 3).sum(1)[count == 1]
    sep = distance.min(1)[count == 1]
    equal(m.separation, sep)
    equal(m.near, near)
    assert np.array_equal(m.isolated, (near == 1) & (sep <= 0.35))
    return m.merge(o.drop(columns=["ra", "dec"]), on="star")


def classify():
    src = catalog()
    d = load("epochs.csv.gz")
    files = load("files.csv")
    assert len(d) == files.transits.sum() and d.source_id.nunique() == files.sources.sum()
    assert files.expected.sum() == len(src)
    assert d.source_id.isin(src.source_id).all() and not d.duplicated([ID, "transit_id"]).any()
    d = d[
        (d.g_n_obs > 6) & (d.g_flux > 0) & np.isfinite(d.g_obs_time) & np.isfinite(d.g_flux)
    ].copy()
    af = d[["af" + str(k) for k in range(1, 10)]].to_numpy().copy()
    af[(d.transit_id // 4096) % 8 == 4, -1] = 0
    is_out = (af == 128).sum(1)
    classes = np.full(len(d), "mixed", dtype="U10")
    classes[(af == 0).all(axis=1)] = "accepted"
    classes[(is_out >= 7) & (np.count_nonzero(af, axis=1) == is_out)] = "rejected"
    classes[(((af // 64) % 2).sum(1) >= 7) & (((af // 128) % 2).sum(1) == 0)] = "prefilter"
    d["state"] = classes
    d = d.merge(src, on=ID, validate="m:1")
    t = Time(d.g_obs_time.values, 2455197.5, scale="tcb", format="jd")
    sun = get_body_barycentric("sun", t).xyz.to_value(u.m)
    a, b = np.radians(d.ra), np.radians(d.dec)
    delay = (
        sun[2] * np.sin(b) + (sun[0] * np.cos(a) + sun[1] * np.sin(a)) * np.cos(b)
    ) / c.to_value(u.m / u.day)
    hjd = t.utc.jd - delay
    d["phi3"] = (hjd - d.t3) % d.p3 / d.p3
    d["phi4"] = (hjd - d.t) % d.p / d.p
    for b in ["g", "bp", "rp"]:
        f = d[b + "_flux"]
        g = f.mask(~np.isfinite(f) | (f <= 0))
        d[b] = g
        ref = g.groupby(d.source_id).agg(["count", "median"])
        d["q" + b] = g / d.source_id.map(ref.loc[ref["count"] >= 15, "median"])
    d["dip"] = d.qg <= 0.8
    d["color"] = d[["qg", "qbp", "qrp"]].notna().all(axis=1)
    d["confirm"] = d.dip & (d.qbp <= 0.9) & (d.qrp <= 0.9)
    return d


def count_at(p, center):
    # Circular interval counts by binary search rather than a matrix of rotations.
    q = np.sort(np.concatenate((p - 1, p, p + 1)))
    return np.searchsorted(q, center + 0.025, side="right") - np.searchsorted(q, center - 0.025)


def compare(t):
    contrasts = load("contrasts.csv").set_index(ID)
    sets = {"all": t}
    for r in load("phase.csv").itertuples():
        s = t[t.isolated] if r.subset == "isolated" else t
        rng = np.random.default_rng(2817)
        shifts = np.zeros(4096)
        counts = []
        ids = []
        for i, h in s.groupby(ID):
            a = h.loc[h.state == "accepted", r.clock].values
            b = h.loc[h.state == r.flag, r.clock].values
            if len(a) < 20 or len(b) == 0:
                continue
            u, v = count_at(a, 0), count_at(b, 0)
            counts.append([len(a), u, len(b), v, u / len(a), v / len(b)])
            ids.append(i)
            if r.clock == "phi3" and r.subset == "full" and r.flag == "rejected":
                row = contrasts.loc[i]
                equal(
                    [
                        row.accepted,
                        row.primary_accepted,
                        row.flagged,
                        row.primary_flagged,
                        row.rate_accepted,
                        row.rate_flagged,
                    ],
                    counts[-1],
                )
                equal(row["diff"], v / len(b) - u / len(a))
            centers = 1 - rng.random(4096)
            shifts += count_at(b, centers) / len(b) - count_at(a, centers) / len(a)
        n = len(ids)
        shifts /= n
        x = np.array(counts)
        differences = x[:, 5] - x[:, 4]
        observed = differences.mean()
        indexes = rng.integers(n, size=(4096, n))
        limits = np.percentile(differences[indexes].mean(axis=1), [2.5, 97.5])
        equal(
            [
                r.stars,
                r.accepted,
                r.primary_accepted,
                r.flagged,
                r.primary_flagged,
                r.mean_accepted,
                r.mean_flag,
                r.contrast,
                r.low,
                r.high,
                r.rotated99,
                r.draws,
                r.rotated_ge,
            ],
            [
                n,
                *x[:, :4].sum(axis=0),
                *x[:, 4:].mean(axis=0),
                observed,
                *limits,
                np.percentile(shifts, 99),
                len(shifts),
                sum(shifts >= observed - 1e-12),
            ],
        )
        sets[r.subset + "_" + r.flag] = s[s.source_id.isin(ids)]
    for r in load("windows.csv").itertuples():
        g = sets[r.subset]
        h = g[g.state == r.state]
        if r.window != "all":
            centers = [0.0] if r.window == "primary" else [0.25, 0.75]
            k = sum(count_at(h[r.clock].values, p) for p in centers)
            chosen = np.zeros(len(h), bool)
            for p in centers:
                chosen |= abs((h[r.clock].values - p + 0.5) % 1 - 0.5) <= 0.025
            assert chosen.sum() == k
            h = h[chosen]
        equal(
            [
                r.visits,
                r.stars,
                r.g_measured,
                r.dips,
                r.bright,
                r.colors,
                r.no_colors,
                r.color_dips,
                r.stars_confirmed,
            ],
            [
                len(h),
                h.source_id.nunique(),
                h.qg.count(),
                h.dip.sum(),
                (h.qg >= 1.2).sum(),
                h.color.sum(),
                (~h.color).sum(),
                h.confirm.sum(),
                h.loc[h.confirm, ID].nunique(),
            ],
        )


def verify_losses(t):
    x = load("losses.csv").set_index(ID)
    assert set(x.index) == set(t.source_id)
    for i, g in t.groupby(ID):
        row = x.loc[i]
        m = g[~g.phi3.between(0.025, 0.975, inclusive="neither")]
        for tag, h in [
            ("total", g),
            ("primary", m),
            ("dip", m[m.dip]),
            ("confirmed", m[m.confirm]),
        ]:
            assert row[tag] == len(h)
            for k in ["accepted", "rejected", "prefilter", "mixed"]:
                assert row[tag + "_" + k] == sum(h.state == k)
        hits = m.loc[m.dip, "state"]
        assert row.lost_all_flags == (len(hits) > 0 and not (hits == "accepted").any())
        assert row.lost_only_128 == (len(hits) > 0 and (hits == "rejected").all())


def check_injections(t):
    tests = load("trials.csv.gz")
    q = tests.set_index([ID, "trial", "subset"])
    assert q.index.is_unique and len(q) == 9 * t.source_id.nunique()
    rng = np.random.default_rng(2818)
    for i, g in t.groupby(ID):
        base = g[["g", "bp", "rp"]].values
        valid = np.isfinite(base).sum(axis=0).min() >= 15
        centers = rng.random(64)
        in_window = np.cos(2 * np.pi * (g.phi3.values[:, None] - centers)) >= np.cos(
            0.025 * 2 * np.pi
        )
        labels = g.state.values
        for trial, scale in [
            ("inject", [0.6, 0.75, 0.75]),
            ("bright", [1.4, 1.25, 1.25]),
            ("zero", [1.0, 1.0, 1.0]),
        ]:
            result = in_window.copy() & valid
            if valid:
                for j, limit in enumerate([0.8, 0.9, 0.9]):
                    f = base[:, j, None] * np.where(in_window, scale[j], 1.0)
                    result &= f <= (limit * np.nanmedian(f, axis=0))
            for state in ("all", "accepted", "rejected"):
                keep = np.ones(len(g), bool) if state == "all" else labels == state
                row = q.loc[(i, trial, state)]
                assert row.valid == valid and row.n == 64
                assert row.sampled == in_window[keep].any(0).sum()
                assert row.detected == result[keep].any(0).sum()
    assert (
        tests.groupby(["trial", "subset"], as_index=False)[["n", "sampled", "detected"]]
        .sum()
        .equals(load("power.csv"))
    )


def supplemental(t):
    x = load("reserved.csv")
    assert len(x) == 235 and x.source_id.is_unique
    import hashlib

    for key, h in x.groupby("batch"):
        assert hashlib.sha256(",".join(map(str, h.source_id)).encode()).hexdigest()[:14] == key
    assert set(x.batch) == set(load("files.csv").batch.iloc[7:16])
    keep = load("contrasts.csv")
    qualified = set(keep.source_id) & set(x.source_id)
    sub = t[t.source_id.isin(qualified) & t.confirm]
    ids = sorted(qualified)
    trial = 1 - np.random.default_rng(2819).random((len(ids), 4096))
    for row in load("colors.csv").itertuples():
        visit = sub[sub.state == row.state]
        stars = visit.source_id.nunique()
        hit = visit[(visit.phi3 <= 0.025) | (visit.phi3 >= 0.975)].source_id.nunique()
        simulations = np.zeros(4096, dtype=int)
        for i, g in visit.groupby(ID):
            simulations += count_at(g.phi3.values, trial[ids.index(i)]) > 0
        equal(
            [
                row.reserved,
                row.eligible,
                row.any_phase,
                row.primary,
                row.rotated_mean,
                row.rotated99,
                row.rotated_ge,
                row.draws,
            ],
            [
                235,
                len(ids),
                stars,
                hit,
                simulations.mean(),
                np.quantile(simulations, 0.99),
                (simulations >= hit).sum(),
                len(simulations),
            ],
        )
    y = load("loss_power.csv").set_index(ID)
    z = load("losses.csv").set_index(ID)
    assert set(y.index) == set(z[z.lost_all_flags].index)
    assert (y.trials == 64).all()
    for col in ["star", "dip", "dip_rejected", "confirmed", "lost_only_128"]:
        assert y[col].equals(z.loc[y.index, col])
    for trial in load("trials.csv.gz").itertuples():
        if trial.source_id in y.index:
            assert y.loc[trial.source_id, trial.subset + "_" + trial.trial] == trial.detected


if __name__ == "__main__":
    t = classify()
    compare(t)
    verify_losses(t)
    check_injections(t)
    supplemental(t)
    print(
        "Verified",
        len(t),
        "eligible visits, phase contrasts, window and loss counts, rotations and injections",
    )
