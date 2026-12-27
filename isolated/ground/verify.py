"""Offline audit. Does not import the pipeline or redo the full BLS search."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

DIR = Path(__file__).resolve().parent
iers.conf.auto_download = False


def table(stem, tic=None):
    rows = pd.read_csv(DIR / (stem + ".csv"))
    return rows if tic is None else rows[rows.tic == tic]


def same(x, y, tol=1.0e-7):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0, equal_nan=True)


def series(tic, counts):
    entry = table("requests", tic).iloc[0]
    obj = SkyCoord(entry.ra, entry.dec, unit="deg")
    d = pd.read_csv(DIR / f"ztf_{tic}.csv.gz")
    assert set(d.tic) == {tic} and d.bjd.is_monotonic_increasing
    separation = SkyCoord(d.ra.to_numpy(), d.dec.to_numpy(), unit="deg").separation(obj).arcsec
    same(separation, d.offset, 1.0e-5)
    valid = (
        (separation <= 1.5)
        & (d.catflags == 0)
        & (d.mag > 12.5)
        & (d.mag < 21)
        & (d.magerr > 0)
        & (d.magerr <= 0.1)
    )
    # No sparse object IDs or duplicate clean exposures in these two cones.
    assert d[valid].groupby("oid").size().min() >= 30 and d[valid].expid.is_unique
    assert (valid == (d.state == "used")).all()
    utc = Time(
        d.mjd.values + d.exptime.values / 172800,
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(-116.863, 33.357, 1706),
    )
    same(utc.utc.jd + utc.light_travel_time(obj, "heliocentric").jd, d.hjd, 0.004 / 86400)
    same(utc.tdb.jd + utc.light_travel_time(obj, "barycentric").jd, d.bjd, 0.002 / 86400)
    same((utc.mjd - 0.5).astype(int), d.night)
    q = d[valid].copy()
    assert tuple(q.groupby("band").size()) == counts
    for _, block in q.groupby("oid"):
        flux = np.power(10.0, (block.mag.median() - block.mag) / 2.5)
        loss = 1 - flux
        scatter = np.median(abs(loss - loss.median())) * 1.4826
        same(loss, block.loss)
        same(np.maximum(max(0.01, scatter), np.log(10) * flux * block.magerr / 2.5), block.noise)
    if tic == 256299188:
        twin = q[q.loss > 0.45]
        assert set(twin.expid) == {169632519, 169632567}
        stream = q[q.oid == twin.oid.iloc[0]]
        for k in ["chi", "sharp"]:
            assert set(stream.nlargest(2, k).expid) == set(twin.expid)
        assert twin.offset.min() > 0.58
    return q


def fit(q, f, loss, mask):
    cycle = np.rint((q.bjd - f.epoch) / f.period)
    inside = abs(q.bjd - f.epoch - cycle * f.period) <= f.duration / 2
    deep = mask & inside & (loss >= 0.03) & (loss >= 3 * q.noise)
    z = np.clip(loss / q.noise, -12, 12)

    def score(i):
        on, off = mask & i, mask & ~i
        if not on.any() or not off.any():
            return 0.0, 0.0
        l = np.array([(z[c] / q.noise[c]).sum() for c in [on, off]])
        v = np.array([1 / (1 / q.noise[c] ** 2).sum() for c in [on, off]])
        depth = l[0] * v[0] - l[1] * v[1]
        return depth, depth / np.sqrt(v.sum())

    amp, snr = score(inside)
    at_half = (
        abs(q.bjd - f.epoch - (np.floor((q.bjd - f.epoch) / f.period) + 0.5) * f.period)
        <= f.duration / 2
    )
    return {
        "points": (mask & inside).sum(),
        "score": snr,
        "deep": deep.sum(),
        "deep_cycles": cycle[deep].nunique(),
        "cycles": cycle[mask & inside].nunique(),
        "deep_nights": q.night[deep].nunique(),
        "clipped_depth": amp,
        "secondary_score": score(at_half)[1],
        "median": loss[mask & inside].median() if (mask & inside).any() else np.nan,
    }


def audits(tic, q):
    top = table(f"forecast_{tic}")
    aliases = table(f"aliases_{tic}")
    inject = table(f"injections_{tic}")
    span = q.bjd.max() - q.bjd.min()
    edges = [0.25, 0.4, 0.6, 0.8, 8, 40, 200, 500]
    trials = sum(
        np.ceil(3 * span * np.log(b / a) / w)
        for a, b, w in zip(edges, edges[1:], [0.04] * 4 + [0.08, 0.12, 0.20])
    )
    assert len(top) == 3 and len(aliases) == 4 and len(inject) == 6
    assert aliases.score.max() < top.iloc[0].score and top.score.is_monotonic_decreasing
    for tab in [top, aliases, inject]:
        for f in tab.itertuples():
            loss = q.loss.copy()
            if tab is not aliases:
                assert f.grid_points == trials
            if tab is inject:
                center = q.bjd.min() + 0.31 * f.input_period
                same(center, f.input_epoch)
                delta = (q.bjd - center) / f.input_period
                add = abs(delta - np.rint(delta)) * f.input_period <= 0.06
                loss.loc[add] = 0.15 + 0.85 * loss[add]
                assert add.sum() == f.n_injected and q.night[add].nunique() == f.nights_injected
                n = (center - f.epoch) / f.period
                good = abs(n - round(n)) * f.period <= 0.06
                ratio = f.period / f.input_period
                assert (good and abs(ratio - 1) * span < 0.12) == f.direct
                assert (
                    good and min(abs(2 * ratio - 1), abs(0.5 * ratio - 1)) * span < 0.12
                ) == f.harmonic
            pooled = fit(q, f, loss, q.tic == tic)
            for key, number in pooled.items():
                if key != "median":
                    same(number, getattr(f, key))
            for band in ["g", "r"]:
                one = fit(q, f, loss, q.band == band)
                for key in ["points", "median", "score"]:
                    same(one[key], getattr(f, band + "_" + ("n" if key == "points" else key)))
            eligible = f.points >= 5 and min(f.deep_cycles, f.deep_nights) >= 3
            assert (
                eligible == f.eligible
                and (eligible and f.score >= 10 and min(f.g_score, f.r_score) >= 3) == f.strong
            )
    assert inject[inject.direct]["rank"].tolist() == [1, 2]
    for f in table("colors", tic).itertuples():
        one = fit(q, f, q.loss, q.band == f.band)
        other = fit(q, f, q.loss, q.band != f.band)
        same(
            [
                one["score"],
                one["deep_nights"],
                other["score"],
                other["points"],
                other["deep_nights"],
            ],
            [f.score, f.deep_nights, f.other_score, f.other_n, f.other_nights],
        )
    primary = top.iloc[0]
    bins = int(np.ceil(primary.period / primary.duration))
    occupancy = np.histogram(((q.bjd - primary.epoch) / primary.period) % 1, bins, (0.0, 1.0))[0]
    assert occupancy.min() > 0
    return top


def controls(tic, q, first):
    other = table("secondary", tic).iloc[0]
    same(first.period, other.period)
    same((other.epoch - first.epoch) * 24, other.offset_hours)
    same(other.offset_hours / (24 * other.period) % 1, other.phase)
    v = table("controls", tic)
    e = table("eclipse_points", tic).set_index("expid")
    dec = table("requests", tic).dec.item()
    dt = [
        (q.bjd - f.epoch) - np.rint((q.bjd - f.epoch) / f.period) * f.period for f in (first, other)
    ]
    off = (abs(dt[0]) > first.duration / 2) & (abs(dt[1]) > other.duration / 2)
    assert set(e.index) == set(q[~off].expid)
    cyc = np.rint((q.bjd - first.epoch) / first.period).astype(int)
    for event, delay, dur in zip(["primary", "secondary"], dt, [first.duration, other.duration]):
        box = abs(delay) <= dur / 2
        for frame in q[box].itertuples():
            siblings = off & (q.oid == frame.oid)
            near = q.loc[abs(q.bjd[siblings] - frame.bjd).nsmallest(80).index]
            p = e.loc[frame.expid]
            assert p.event == event and p.band == frame.band and p.cycle == cyc[frame.Index]
            same(
                [p.bjd, p.loss, p.score, p.hours],
                [frame.bjd, frame.loss, frame.loss / frame.noise, delay[frame.Index] * 24],
            )
            same(p.east, 3600 * (frame.ra - near.ra.median()) * np.cos(np.deg2rad(dec)))
            same(p.north, 3600 * (frame.dec - near.dec.median()))
        for _, r in v[v.event == event].iterrows():
            band = (q.tic == tic) if r.band == "both" else q.band == r.band
            in_box = band & box
            deep = in_box & (q.loss >= 0.03) & (q.loss >= 3 * q.noise)
            same(
                [in_box.sum(), deep.sum(), q.night[deep].nunique(), cyc[deep].nunique()],
                [r.n, r.n_deep, r.nights, r.cycles],
            )
            same([q.loss[in_box].median(), q.loss[band & off].median()], [r["median"], r.outside])
            for parity, label in enumerate(["even", "odd"]):
                sample = q.loss[in_box & (cyc % 2 == parity)]
                same([len(sample), sample.median()], [r[label + "_n"], r[label + "_median"]])
            motion = e.loc[q.expid[in_box], ["east", "north"]].median()
            same([motion.east, motion.north, np.linalg.norm(motion)], [r.east, r.north, r.radial])
    assert v[v.band == "both"].radial.max() < 0.019
    secondary = table("../secondary/summary", tic).iloc[0]
    expected = {256299188: [6, 6, 0.758], 229944268: [8, 12, -0.024]}[tic]
    same([secondary.supported, secondary.measured, secondary.centroid_hours], expected, 0.0005)
    assert secondary.passed and abs(secondary.centroid_hours) < other.tolerance * 24


def timings(tic, top, study):
    # Keep integer identifiers as integers, including in heterogeneous rows.
    x = table("counterparts", tic).to_dict("records")[0]
    values = table(f"../{study}/ranked")
    obs = values[values.source_id == x["source"]].to_dict("records")[0]
    frames = table(f"../{study}/images")
    row = frames[(frames.source_id == x["source"]) & (frames["shift"] == 0) & (frames.offset == 0)]
    assert len(row) == 1 and row.quality.item() == 0
    assert row.transit_id.item() == x["transit"] == obs["transit_id"]
    assert row["index"].item() == x["frame"] and x["sector"] == obs["sector"]
    stamp = Time(2455197.5, obs["g_obs_time"], format="jd", scale="tcb").tdb.jd
    bounds = row[["start", "end"]].values[0] - obs["tdb"] + stamp
    same(bounds, [x["start"], x["end"]])
    assert bounds[0] <= stamp <= bounds[1]
    pool = table("../repeat/locked", tic)
    tess = pool[(pool.sign == 1) & (pool["rank"] == 1)].iloc[0]
    same(
        [x["gaia"], x["frame_mid"], x["tess_epoch"], x["tess_period"], x["tess_width"]],
        [stamp, bounds.mean(), 2457000 + tess.epoch, tess.period, tess.width],
    )
    tests = table("test", tic)
    assert len(tests) == 9 and tests[tests["rank"] == 1].inside.all()
    for r in tests.itertuples():
        f = top.iloc[r.rank - 1]
        d = x[r.measurement]
        k = round((d - f.epoch) / f.period)
        pred = f.epoch + k * f.period
        same(
            [d, k, pred, (d - pred) * 24, (d - pred) * 2 / f.duration],
            [r.time, r.k, r.predicted, r.hours, r.half_widths],
        )
        assert r.inside == (abs(d - pred) <= f.duration / 2)
    return abs(x["tess_period"] / top.iloc[0].period - 1) * 1.0e6


def image_pair():
    all_data = pd.read_csv(DIR / "ztf_256299188.csv.gz")
    stream = all_data[(all_data.oid == 1857215400002526) & (all_data.state == "used")]
    chosen = stream.loc[(stream.mjd - 59450.32545).abs().nsmallest(6).index].sort_values("mjd")
    rows, stars = table("pair"), table("pair_psf")
    frames = np.load(DIR / "pair.npz")
    same(chosen.expid, rows.expid)
    same(chosen.expid, frames["expid"])
    same(1 - chosen.loss, rows.psf_ratio)
    same(chosen.bjd, rows.bjd)
    assert rows.visit.to_list() == ["control"] * 2 + ["pair"] * 2 + ["control"] * 2
    for i, r in enumerate(rows.itertuples()):
        d = frames["images"][i].astype(float)
        mask = frames["masks"][i].astype(int)
        x, y = np.meshgrid(np.arange(d.shape[1]) - r.x, np.arange(d.shape[0]) - r.y)
        radius2 = x * x + y * y
        bkg = np.median(d[(radius2 >= 81) & (radius2 <= 196)])
        same(bkg, r.sky)
        data = (d - bkg) / 10 ** (0.4 * (r.zp - 26))
        same([data[radius2 <= 9].sum(), data[radius2 <= 36].sum()], [r.f3, r.f6])
        core = radius2 <= 16
        same([np.average(k[core], weights=data[core]) for k in [x, y]], [r.dx, r.dy])
        detections = (mask[core] >> 11) & 1
        assert np.isin(mask[core], [0, 2, 2050]).all() and r.other_bits == r.infobits == 0
        fitted = stars[(stars.expid == r.expid) & (stars.control == 0)]
        assert len(fitted) == detections.sum() == r.bit11 == 1 + (r.visit == "pair")
        assert fitted.from_target.max() < 2
        if r.visit == "pair":
            apart = np.hypot(*np.diff(fitted[["x", "y"]].to_numpy(), axis=0)[0])
            assert 2 < apart < 2.25
    base = rows[rows.visit == "control"]
    for col in ["f3", "f6"]:
        same(rows[col] / base[col].median(), rows[col + "_ratio"])
    same(np.hypot(rows.dx - base.dx.median(), rows.dy - base.dy.median()), rows["shift"])
    pair = rows[rows.visit == "pair"]
    assert (pair.psf_ratio < 0.51).all() and (abs(pair.f6_ratio - 1) < 0.01).all()
    same(
        stars.corrected,
        stars.flux * 10 ** (0.4 * (26 - stars.expid.map(rows.set_index("expid").zp))),
        0.01,
    )
    nearby = stars[stars.control > 0].pivot(index="expid", columns="control", values="corrected")
    ratios = nearby.loc[pair.expid] / nearby.loc[base.expid].median()
    assert ratios.notna().sum(axis=1).to_list() == [3, 5]
    assert ratios.min().min() > 0.98 and ratios.max().max() < 1.10
    print(
        "Off-phase pair   2 PSF positions each   6-pixel flux ratios",
        pair.f6_ratio.round(4).to_list(),
    )


def nearby():
    records = table("neighborhood")
    brackets = table("t16_brackets")
    assert len(brackets) == 64
    hashes = {
        "roth": "794bb20e680229e9c47dd8dd8f63b2bb402fd9c7752545a8c943da21609184b9",
        "roth2": "04a47c9979ba7cc057b9d31f860789e10037552a8222d9e8be6edb4947425d88",
        "liu_erratum": "1c5386d76decee91b76dbf1ae80efe164bff298d6b09d9142c8dd112c5d30141",
    }
    for tic, n in [(256299188, 4), (229944268, 12)]:
        here = records[records.tic == tic].set_index("table")
        assert len(here) == 18 and here.index.is_unique
        assert here[["tic_matches", "gaia_matches", "within_40"]].fillna(0).to_numpy().sum() == 0
        assert here.nearest_arcsec.dropna().min() > 40
        for key, digest in hashes.items():
            assert here.loc[key, "sha256"] == digest
        assert here.loc["roth", "with_coords"] == 10925 and pd.isna(
            here.loc["roth2", "with_coords"]
        )
        assert here.loc["liu_erratum", "rows"] == 18290 and here.loc["phen2", "rows"] == 20196
        links = table("tic_neighbors", tic)
        stars = table("neighbors", tic)
        assert set(links.gaia_dr3) == set(stars[stars.arcsec <= 40].source)
        assert not links.archive_toi.any() and not links.exofop_toi.any()
        assert len(table("planet_checks")) == 3
        cones = table("cone_checks", tic)
        assert len(cones) == 22 and cones.catalog.is_unique
        assert cones[cones.catalog != "IV/38/tic"].hits.sum() == 0 and cones.hits.sum() == n
        center = table("requests", tic).iloc[0]
        origin = SkyCoord(center.ra, center.dec, unit="deg")
        for kind, name, key in [("tic", "tic_neighbors", "id"), ("gaia", "neighbors", "source")]:
            tab = table(name, tic)
            dist = origin.separation(
                SkyCoord(tab.ra.to_numpy(), tab.dec.to_numpy(), unit="deg")
            ).arcsec
            wanted = set(tab[dist <= 40][key])
            assert len(wanted) == n
            for source, count in [("roth", 11143), ("roth2", 411)]:
                q = brackets[
                    (brackets.tic == tic) & (brackets["table"] == source) & (brackets.kind == kind)
                ]
                assert (
                    len(q) == n and set(q["query"]) == wanted and here.loc[source, "rows"] == count
                )
                for item in q.itertuples():
                    assert 0 <= item.index <= item.count <= count
                    if item.index:
                        assert item.lower < item.query
                    if item.index < item.count:
                        assert item.upper > item.query
    print("T16 excludes all 16 TIC and 16 Gaia labels in both lists. Liu erratum has no match.")


if __name__ == "__main__":
    for tic, study, counts in [
        (256299188, "january", (1192, 1248)),
        (229944268, "sky", (1268, 1403)),
    ]:
        q = series(tic, counts)
        f = audits(tic, q)
        controls(tic, q, f.iloc[0])
        delta = timings(tic, f, study)
        print(
            f"TIC {tic}   {len(q)} clean exposures   {f.iloc[0].period:.6f} d   TESS difference {delta:.1f} ppm"
        )
    image_pair()
    nearby()
    prior = table("prior_matches")
    assert prior[prior.nearest_id == "EMONT V54499"].reported_period.item() == 40.9658047
    assert prior[prior.catalog.str.contains("279/50/table[34]")].within_40.sum() == 0
    assert prior[prior.catalog.str.contains("279/50/table2")].exact_id.tolist() == [1, 0]
    assert prior[prior.catalog.str.startswith("Liu")].within_40.tolist() == [0, 0]
    assert prior[prior.catalog.str.startswith("emont")].within_40.tolist() == [1, 0, 0, 0]
    print(
        "Offline check passed for locked and diagnostic windows, injections, controls and counterpart times."
    )
