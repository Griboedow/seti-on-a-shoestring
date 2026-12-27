"""Independent, offline star-by-star check on the frozen catalog and recovered epochs."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / name)


def verify_catalog():
    pool = read("catalog.csv.gz")
    s = read("sample.csv.gz")
    assert pool.source_id.is_unique and s.source_id.is_unique
    assert (pool.cell == pool.source_id.to_numpy() >> 51).all()
    assert pool.phot_g_mean_mag.between(10, 14.5).all()
    assert pool.phot_g_n_obs.ge(200).all() and pool.phot_g_n_outlier.ge(7).all()
    assert (pool[["phot_bp_n_outlier", "phot_rp_n_outlier"]] >= 1).all().all()
    expected = []
    for cell, g in pool.groupby("cell"):
        z = sorted(
            [
                r
                for r in g.itertuples()
                if r.phot_g_n_outlier <= 30
                and r.ruwe < 1.4
                and r.ipd_frac_multi_peak <= 2
                and pd.isna(r.phot_variable_best_class)
                and r.phot_variable_flag in ("NON_VARIABLE", "POSSIBLE")
                and r.phot_g_flux_mad < 0.01 * r.phot_g_flux_median
            ],
            key=lambda r: (-r.phot_g_n_outlier, r.phot_rp_mean_mag, r.source_id),
        )
        assert [r.source_id for r in z[:72]] == s.loc[s.cell == cell, "source_id"].tolist()
        expected += z
    print(len(expected), "eligible stars,", len(s), "selected")
    return s


def norm(a):
    y = a[np.isfinite(a) & (a > 0)]
    return 1 - a / np.median(y), len(y)


def main():
    s = verify_catalog()
    b = read("batches.csv")
    v = read("epochs.csv.gz")
    assert not v.duplicated(["source_id", "transit_id"]).any()
    assert set(v.source_id) <= set(s.source_id)
    n = v.groupby("source_id").size().to_dict()
    for r in b.itertuples():
        ids = s[(s.cell == r.cell) & (s.group == r.group)].source_id.tolist()
        assert sha256(",".join(map(str, ids)).encode()).hexdigest()[:16] == r.batch
        assert r.sources == sum(i in n for i in ids) and r.transits == sum(n.get(i, 0) for i in ids)
    assert b.transits.sum() == len(v)
    print(len(v), "Gaia visits,", len(n), "stars")
    d = read("counts.csv").set_index("source_id")
    hits = {}
    for k, data in v.groupby("source_id"):
        f = data[
            data.g_n_obs.ge(7)
            & data.g_flux.gt(0)
            & np.isfinite(data.g_obs_time)
            & np.isfinite(data.g_flux)
        ]
        g, ng = norm(f.g_flux.to_numpy())
        bp, nb = norm(f.bp_flux.to_numpy())
        rp, nr = norm(f.rp_flux.to_numpy())
        robust = 1.4826 * np.median(abs(g - np.median(g)))
        ids = f.transit_id.to_numpy()
        clip = np.zeros(len(f), int)
        for j in range(1, 10):
            ok = ((ids >> 12) & 7) != 4 if j == 9 else np.ones(len(f), bool)
            clip += ok & (f["af" + str(j)].to_numpy() & 128 != 0)
        flag = clip >= 7
        enough = ng >= 25 and min(nb, nr) >= 15
        assert enough == d.at[k, "enough"] and flag.sum() == d.at[k, "clipped"]
        if not enough:
            continue
        for sign, label in [(1, "dip"), (-1, "rise")]:
            ix = np.flatnonzero((sign * g >= 0.02) & (sign * g >= 6 * robust))
            assert len(ix) == d.at[k, label + "_n"]
            if len(ix) != 1 or not flag[ix[0]]:
                continue
            i = ix[0]
            cut = max(0.005, 0.25 * sign * g[i])
            hits[k, ids[i]] = (label, sign * bp[i] >= cut and sign * rp[i] >= cut)
        controls = np.flatnonzero(flag & (g >= 0.005))
        if len(controls):
            i = min(controls, key=lambda j: (-g[j], ids[j]))
            hits.setdefault((k, ids[i]), ("control", False))
    t = read("triggers.csv")
    assert set(hits) == set(zip(t.source_id, t.transit_id))
    for r in t.itertuples():
        label, colors = hits[r.source_id, r.transit_id]
        assert getattr(r, label)
        if label != "control":
            assert getattr(r, label + "_both") == colors
    print(len(t), "events and controls,", sum(t.test), "primary triggers")
    u = read("coverage.csv")
    assert set(zip(u.source_id, u.transit_id)) == set(hits)
    merged = u.merge(t, on=["source_id", "transit_id"], validate="1:1")
    bjd = Time(merged.g_obs_time.to_numpy() + 2455197.5, scale="tcb", format="jd").tdb.jd
    np.testing.assert_allclose(merged.bjd, bjd - 2457000, rtol=0, atol=1.0e-8)
    expected = merged[merged.on_chip & ~merged.rise].copy()
    expected["key"] = np.select(
        [expected.test, expected.dip, expected.dip_both], [0, 1, 2], default=3
    )
    expected = expected.sort_values(["key", "proxy", "source_id"], ascending=[True, False, True])
    assert expected.transit_id.tolist() == read("ranked.csv").transit_id.tolist()
    print("Time conversion and candidate ordering verified")


if __name__ == "__main__":
    main()
