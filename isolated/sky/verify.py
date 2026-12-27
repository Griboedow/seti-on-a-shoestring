"""Recompute events from each saved Gaia series, independently of the bulk screen."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / name)


def stats(x):
    y = x[np.isfinite(x) & (x > 0)]
    center = np.median(y)
    return 1 - x / center, 1.4826 * np.median(np.abs(y - center)) / center, len(y)


def verify_series(g, r):
    assert (g.g_n_obs >= 7).all() and (g.g_flux > 0).all() and g.g_obs_time.notna().all()
    loss, s, n = stats(g.g_flux.to_numpy())
    assert n >= 25 and s / 1.4826 < 0.01 and 2500 <= g.g_flux.median() <= 1.8e6
    sign = 1 if r.dip_both else -1
    (idx,) = np.flatnonzero((sign * loss >= 0.10) & (sign * loss >= 8 * s))
    t = g.iloc[idx]
    assert int(g.transit_id.iloc[idx]) == r.transit_id and bool(r.rise_both) == (sign < 0)
    np.testing.assert_allclose([loss[idx], s], [r.loss, r.scatter], rtol=1e-8)
    for k in ["bp", "rp"]:
        contrast, sigma, count = stats(g[k + "_flux"].to_numpy())
        assert count >= 15 and sign * contrast[idx] >= max(0.04, 0.40 * sign * loss[idx], 3 * sigma)
        np.testing.assert_allclose(contrast[idx], getattr(r, k + "_loss"), rtol=1e-8)
    n = 8 if (int(r.transit_id) >> 12) % 8 == 4 else 9
    flags = [int(t[f"af{j}"]) for j in range(1, n + 1)]
    assert sum(bool(f & 128) for f in flags) == r.rejected
    assert any(f not in (0, 128) for f in flags) == r.extra


def main():
    v = read("visits.csv.gz")
    e = read("events.csv.gz")
    m = read("files.csv")
    assert e.source_id.is_unique and set(v.source_id) == set(e.source_id)
    assert not v.duplicated(["source_id", "transit_id"]).any()
    assert not set(v.source_id) & set(read("../gaia/sample.csv.gz").source_id)
    q = m.sort_values("first")
    assert np.all(q["last"].to_numpy()[:-1] < q["first"].to_numpy()[1:])
    assert (m.interior + m.boundary + m.excluded == m.sources).all()
    assert (m.trials == m.quiet).all() and len(m) == 76
    rows = {r.source_id: r for r in e.itertuples()}
    for key, u in v.groupby("source_id"):
        verify_series(u, rows[key])
    for f in m.itertuples():
        t = e[e.file == f.file]
        assert len(t) == f.dip_color + f.rise_color
        assert t.dip_both.sum() == f.dip_color
        assert len(t[t.dip_both & (t.rejected >= 7)]) == f.clipped_dip
        assert len(t[t.rise_both & (t.rejected >= 7)]) == f.clipped_rise
        assert t.source_id.between(f.first + 1, f.last - 1).all()
    print(len(v), "eligible visits independently checked for", len(e), "three-band events")
    c = read("catalog.csv.gz").set_index("source_id")
    a = read("selection.csv").set_index("source_id")
    u = read("coverage.csv").set_index("source_id")
    assert set(u.index) == set(e.source_id[e.dip_both])
    targets = []
    for r in e.itertuples():
        k = r.source_id
        y = c.loc[k]
        seen = y.phot_g_n_outlier > 6 and min(y.phot_bp_n_outlier, y.phot_rp_n_outlier) > 0
        passed = (
            y.phot_variable_flag in ("POSSIBLE", "NON_VARIABLE")
            and pd.isna(y.phot_variable_best_class)
            and y.ruwe < 1.4
            and y.ipd_frac_multi_peak <= 2
        )
        assert bool(a.at[k, "count_pass"]) == seen and bool(a.at[k, "suitable"]) == passed
        if not r.dip_both:
            continue
        tier = 2 if r.rejected < 7 else int(seen)
        assert a.at[k, "kind"] == ("miss", "pass", "comparison")[tier]
        if u.at[k, "camera"] > 0 and passed:
            targets.append((tier, -r.loss * 10 ** (-0.4 * y.phot_rp_mean_mag), k))
    ranked = read("ranked.csv")
    assert [s[-1] for s in sorted(targets)] == ranked.source_id.tolist()
    t = Time(ranked.g_obs_time.to_numpy() + 2455197.5, format="jd", scale="tcb").tdb.jd
    np.testing.assert_allclose(t - 2457000, ranked.bjd, atol=1e-8, rtol=0)
    assert ((ranked.bjd - ranked.tdb).abs() < 0.006).all()
    print(len(ranked), "TESS opportunities verified, counts and order match")


if __name__ == "__main__":
    main()
