"""Sensitivity to the W1 saturation ceiling using cached exposures only.

Run after colour.py. Fresh pools repeat the original W1 magnitude and
coverage cuts. Fixed pools keep the stars admitted at 7% in that campaign.
Common rows use the same frames and the same W1-selected stars in both bands.
Saturation percentages are arithmetic means of w1sat over retained frames,
before scan averaging. Counts marked zero are frames with w1sat equal to zero.
"""
import gzip
import hashlib
import io

import numpy as np
import pandas as pd

from colour import ROOT, loss
from measure import A, Time, c, fits, get_body_barycentric, u
from retrieve import D, DTYPE, R, SCR, save

FLOOR = ROOT.parent / "floor"
SCAN = ["star", "run", "scan_id"]
FRAME = SCAN + ["frame_num"]


def frames(band, stars):
    folder = ROOT if band == 1 else FLOOR
    parts = []
    for r in pd.read_csv(folder / "files.csv").itertuples():
        if r.run == "field":
            continue
        raw = gzip.decompress((SCR / (r.query[:16] + ".csv.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == r.sha256
        parts.append(pd.read_csv(io.BytesIO(raw), dtype=DTYPE).assign(run=r.run))
    d = pd.concat(parts, ignore_index=True).rename(columns={"idx_in": "star"})
    d = d.merge(stars, on="star", validate="many_to_one")
    age = (d.mjd - 57388.5) / 365.25 * (d.star == 0)
    d["off"] = np.hypot((d.ra - d.a) * 3600 * np.cos(np.radians(d.b)) - .290189 * age,
                        (d.dec - d.b) * 3600 + .788782 * age)
    k = f"w{band}"
    good = ((d.off <= 1.5) & (d.qual_frame > 0) & (d.sso_flg == 0)
            & (d.cc_flags.str[band-1] == "0") & (d.moon_masked.str[band-1] == "0")
            & (d[k+"rchi2"] <= 5) & (d[k+"sigmpro"] > 0)
            & ((d.run != "neo") | (d.mjd >= 56658)))
    d = d[good].sort_values("off").copy()
    flux = {1: 309540., 2: 171787.}[band] * 10**(-.4*d[k+"mpro"])
    d["w"] = 1. / (.4*np.log(10)*flux*d[k+"sigmpro"])**2
    d["wf"] = d.w * flux
    return d


def visits(d):
    z = d.groupby(SCAN).agg(w=("w", "sum"), wf=("wf", "sum"), mjd=("mjd", "mean"),
                            a=("a", "first"), b=("b", "first")).reset_index()
    z = z.sort_values(["star", "mjd"])
    z["y"] = z.wf / z.w
    z["run_id"] = z.groupby("star").mjd.diff().gt(10).cumsum()
    t = Time(z.mjd.to_numpy(), format="mjd", scale="utc")
    a, b = np.radians(z[["a", "b"]].to_numpy().T)
    n = np.c_[np.cos(a)*np.cos(b), np.sin(a)*np.cos(b), np.sin(b)]
    xyz = get_body_barycentric("earth", t).xyz.to_value(u.au).T
    bjd = t.tdb.jd + (xyz*n).sum(1)*(u.au/c).to(u.day).value
    z["phase"] = ((bjd - A.epoch) / A.period) % 1.
    return fits(z).pivot(index="star", columns="visit", values="mean")


def run():
    v = pd.read_csv(FLOOR / "controls.csv")
    stars = v.loc[(v.w1mpro - 7.98).abs() <= .10 + 1e-9, ["star", "ra", "dec"]].copy()
    stars.columns = ["star", "a", "b"]
    stars.loc[-1] = [0, R, D]
    raw, other = frames(1, stars), frames(2, stars)
    other = other[other.w2sat == 0].drop_duplicates(FRAME)
    original = pd.read_csv(ROOT / "comparison.csv").query("width == .10 and model == 'grey'")
    fixed, rows = {}, []
    for cap, common in [(7, False), (9, False), (10, False), (14, False), (7, True)]:
        d = raw[raw.w1sat.between(0., cap/100)].drop_duplicates(FRAME)
        if common:
            keys = d[FRAME].merge(other[FRAME], on=FRAME, validate="one_to_one")
            d = d.merge(keys, on=FRAME, validate="one_to_one")
            paired = other.merge(keys, on=FRAME, validate="one_to_one")
            np.testing.assert_allclose(d.set_index(FRAME).mjd.sort_index(),
                                       paired.set_index(FRAME).mjd.sort_index(), atol=1e-7, rtol=0.)
            w2 = visits(paired)
        t = visits(d)
        for j, early in enumerate(["four", "three"]):
            eligible = t.index[(t.index != 0) & t[j].notna() & (t.iloc[:, 2:].count(axis=1) >= 10)]
            fixed.setdefault(j, eligible)
            for pool, refs in [("fresh", eligible), ("fixed", fixed[j])]:
                assert refs.isin(eligible).all()
                a, n = loss(t, refs, 0, j)
                w1_loss = a*t.loc[0, j]
                if cap == 7 and not common:
                    base = original[original.early == j].iloc[0]
                    assert len(refs) == base.stars and n == base.visits
                    np.testing.assert_allclose(w1_loss, base.w1_loss, atol=1e-9, rtol=0.)
                row = dict(early=j, cap_pct=cap, common=common, pool=pool, refs=len(refs),
                           visits=n, w1_loss_mJy=w1_loss, w2_loss_mJy=np.nan)
                if common:
                    assert t.notna().equals(w2.notna())
                    b, n2 = loss(w2, refs, 0, j)
                    assert n == n2
                    row["w2_loss_mJy"] = b*w2.loc[0, j]
                for label, ids in [("target", [0]), ("refs", refs)]:
                    for season, name in [("early", early), ("late", "neo")]:
                        prefix = label + "_" + season
                        pre = raw[(raw.run == name) & raw.star.isin(ids)]
                        s = d.loc[(d.run == name) & d.star.isin(ids), "w1sat"]
                        row[prefix+"_before"] = len(pre.drop_duplicates(FRAME))
                        row[prefix+"_kept"] = len(s)
                        row[prefix+"_zero"] = (s == 0).sum()
                        row[prefix+"_sat_pct"] = 100*s.mean()
                rows.append(row)
    save(pd.DataFrame(rows), ROOT / "saturation.csv")


if __name__ == "__main__":
    run()
