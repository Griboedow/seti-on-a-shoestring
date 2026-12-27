"""Offline cross-check from saved measurements, independent of both selectors."""

import hashlib
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent
iers.conf.auto_download = False


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def same(a, b, epsilon=1e-7):
    np.testing.assert_allclose(a, b, rtol=1.0e-8, atol=epsilon, equal_nan=True)


def directions(table):
    a, d = np.deg2rad(table.ra), np.deg2rad(table.dec)
    return np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]).T


def ground():
    plan = (ROOT / "plan.md").read_text()
    fingerprint = hashlib.sha256((ROOT / "nominations.csv").read_bytes()).hexdigest()
    assert fingerprint == "c0208d22194026e83a18b57a16a4c0bd5481b77ef2ab9c6bf64678f976bb1d61"
    for name in ("queue.csv", "crossings.csv"):
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() in plan
    queue, z, c, e, sky, n = [
        read(k) for k in ("queue", "crossings", "census", "exposures", "sky", "nominations")
    ]
    z = z.merge(queue[["field", "rcid", "n"]].assign(q=queue.index))
    assert len(queue) == len(c) == 84 and len(z) == len(e) == 2131 and z.expid.nunique() == 374
    assert (z.groupby("q").size().values == queue.n.values).all()
    assert (
        (z.infobits >= 33554432).all() and (z.exptime == 30).all() and z.filtercode.eq("zg").all()
    )
    merged = e.merge(z, on=["q", "expid"], validate="one_to_one")
    assert len(merged) == len(e) and (merged.max_delta <= 2).all()
    assert (
        e[["missing", "unflagged", "other", "poor_error", "eligible"]].sum(axis=1)
        == e.q.map(c.set_index("q").isolated)
    ).all()
    for data, chain in [
        (
            c,
            [
                "objects",
                "ten_clean",
                "hundred",
                "bright",
                "stable",
                "quiet",
                "isolated",
                "measured",
                "supported",
            ],
        ),
        (e, ["eligible", "enough", "support", "pass40", "pass25", "pass12", "pass0", "single"]),
        (e, ["support", "alone40", "alone25", "alone12", "single"]),
        (e, ["raw_up", "mirror", "mirror_single"]),
        (e, ["raw_down", "pass0"]),
    ]:
        assert (np.diff(data[chain].to_numpy(), axis=1) <= 0).all()
    with np.load(ROOT / "inspection.npz") as data:
        a, ref = pd.DataFrame(data["events"]), data["neighbors"]
    order = np.where(ref["oid"] == 0, np.inf, ref["arcsec"])
    assert (order[:, 1:] >= order[:, :-1]).all() and np.nanmax(ref["arcsec"]) <= 360.0
    assert not (ref["oid"] == a.oid.to_numpy()[:, None]).any()
    f = ref["flux"].astype(float)
    err = ref["magerr"].astype(float)
    factor = 0.4 * np.log(10.0)
    a["nref"] = np.isfinite(f).sum(axis=1)
    a["nlow"] = (f <= 0.90).sum(axis=1)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        v = np.nanmedian(f, axis=1)
        mad = 1.4826 * np.nanmedian(abs(f - v[:, None]), axis=1)
        err_med = np.nanmedian(np.sqrt(ref["scatter"] ** 2 + (factor * f * err) ** 2), axis=1)
    a["median"], a["mad"] = v, mad
    a["se"] = np.maximum(mad, err_med) * np.sqrt(0.5 * np.pi / a.nref.clip(lower=1))
    a["support"] = (a.nref >= 5) & (a.nlow <= 1) & (abs(v - 1) <= 0.04) & (mad <= 0.04)
    a["loss"] = 1 - a.flux / v
    a["z"] = (v - a.flux) / np.sqrt(a["se"] ** 2 + a.scatter**2 + (factor * a.flux * a.magerr) ** 2)
    a["raw_down"], a["raw_up"] = a.flux <= 0.88, a.flux >= 1.12
    a["pass0"] = a.support & a.raw_down & (a.flux <= 0.88 * v) & (a.z >= 5)
    a["mirror"] = a.support & a.raw_up & (a.flux >= 1.12 * v) & (a.z <= -5)
    a["single"] = a.pass0 & (a.groupby("sky").pass0.transform("sum") == 1)
    a["mirror_single"] = a.mirror & (a.groupby("sky").mirror.transform("sum") == 1)
    for k in ("raw_down", "raw_up", "pass0", "mirror", "single", "mirror_single"):
        b = (
            a.groupby(["q", "expid"])[k]
            .sum()
            .reindex(e.set_index(["q", "expid"]).index, fill_value=0)
        )
        np.testing.assert_array_equal(e[k].values, b.values)
    assert a[a.pass0].sky.nunique() == sky.down_sources[0]
    assert a[a.mirror].sky.nunique() == sky.up_sources[0]
    assert a[a.single].expid.nunique() == sky.single_exposures[0]
    chosen = []
    matches = a[a.single].sort_values(["z", "oid"], ascending=[False, True])
    coords = directions(a)
    for r in matches.itertuples():
        if len(chosen) == 72:
            break
        if chosen and (
            r.expid in a.expid.loc[chosen].values
            or cdist(coords[[r.Index]], coords[chosen]).min() <= 2 * np.sin(np.deg2rad(15 / 3600))
        ):
            continue
        chosen.append(r.Index)
    assert len(chosen) == n.primary.sum() == sky.nominated[0]
    assert n.oid.is_unique and n.expid.is_unique
    prim = n[n.primary]
    assert np.array_equal(a.oid.loc[chosen].values, prim.oid.values)
    assert np.array_equal(a.expid.loc[chosen].values, prim.expid.values)
    observed = n.merge(
        a, on=["q", "oid", "expid"], suffixes=("_csv", "_audit"), validate="one_to_one"
    )
    assert len(observed) == len(n)
    for col in ("flux", "magerr", "ra", "dec", "median", "nref", "nlow", "mad", "se", "z", "loss"):
        same(observed[col + "_csv"], observed[col + "_audit"])
    site = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    utc = Time(n.obsjd.to_numpy(), 15.0 / 86400.0, scale="utc", format="jd", location=site)
    obs = get_body_barycentric("earth", utc).xyz.to_value("au") + site.get_gcrs_posvel(utc)[
        0
    ].xyz.to_value("au")
    expected = utc.tdb.jd - 2457000 + 499.00478384 * np.sum(obs.T * directions(n), axis=1) / 86400
    assert np.max(abs(expected - n.btjd)) * 86400 < 0.001

    context, peers = read("context"), read("peers")
    for r in context.itertuples(index=False):
        a = peers[peers["rank"] == r.rank]
        nomination = n.iloc[r.rank - 1]
        assert len(a) == r.n and int(a.same_quadrant.sum()) == r.n_same
        assert (abs(a.mag - nomination.mag) <= 0.250001).all() and (a.oid != nomination.oid).all()
        same(np.median(a.loss), r.median)
        same(np.median(abs(a.loss - r.median)) * 1.4826, r.mad)
        same((nomination.loss - r.median) / r.mad, r.peer_z)
        assert int(sum(a.loss >= nomination.loss)) == r.larger
        assert int(sum(a.loss <= -nomination.loss)) == r.opposite
    gaia = read("gaia")
    primary = n[n.primary]
    assert set(gaia["rank"]) == set(primary["rank"])
    for k, data in gaia.groupby("rank"):
        pos = directions(n.iloc[[k - 1]])[0]
        distances = 7200 * np.rad2deg(
            np.arcsin(0.5 * np.linalg.norm(directions(data) - pos, axis=1))
        )
        same(data.arcsec, distances, 1.0e-6)
        assert np.min(distances) < 0.15 and np.max(distances) <= 47.0
    g = gaia[(gaia["rank"] == 12) & (gaia.arcsec < 31.5)].sort_values("arcsec")
    assert len(g) == 2 and g.source_id.iloc[0] == 1648760193142477056
    assert 4.62 < np.diff(g.phot_rp_mean_mag)[0] < 4.63
    print(
        "Palomar",
        e.eligible.sum(),
        "eligible,",
        e.single.sum(),
        "singleton losses,",
        n.primary.sum(),
        "primary predictions.",
    )
    return n


def photometry(times, g, f, e):
    before = np.flatnonzero(g & (times >= -3600) & (times <= -600))
    after = np.flatnonzero(g & (times >= 600) & (times <= 3600))
    core = np.flatnonzero(g & (np.abs(times) < 400))

    def duration(x):
        return max(0.0, min(x + 100.0, 300.0) - max(x - 100.0, -300.0)) / 200.0

    weights = np.array([duration(times[j]) for j in core])
    cover = weights.sum() / 3.0
    valid = (
        g[19]
        and g[20]
        and times[19] <= 0 <= times[20]
        and abs(times[20] - times[19] - 200) <= 2
        and cover >= 0.95
        and len(before) >= 8
        and len(after) >= 8
    )
    if not valid:
        return None
    l, r = np.median(f[before]), np.median(f[after])
    b = 0.5 * (l + r)
    if b <= 0:
        return None
    mad = 1.4826 * np.median(np.abs(np.r_[f[before] - l, f[after] - r]))
    common = max(mad, np.median(np.r_[e[before], e[after]]))
    vb = np.pi / 8 * (1 / len(before) + 1 / len(after)) * common**2
    ivar = np.maximum(mad, e[core]) ** -2
    precision = np.dot(weights**2, ivar)
    if precision <= 0:
        return None
    alpha = weights * ivar / precision
    error = np.sqrt(1 / precision + np.sum(alpha) ** 2 * vb)
    amplitude = np.dot(alpha, b - f[core])
    a1, a2 = [(b - f[j]) / np.sqrt(max(mad, e[j]) ** 2 + vb) for j in (19, 20)]
    signal = amplitude / error
    return {
        "coverage": cover,
        "z1": a1,
        "z2": a2,
        "z": signal,
        "score": min(signal, 2 * a1, 2 * a2),
        "depth": amplitude / b,
        "normal": b,
        "amp": amplitude,
        "err": error,
        "b_err": np.sqrt(vb),
        "mad": mad,
    }


def space(n):
    sources, valid, inj = [read(k) for k in ("movies", "validation", "injections")]
    assert np.array_equal(n["rank"], sources["rank"])
    assert np.array_equal(sources.loc[sources.source != "outside", "rank"], valid["rank"])
    limit = 0.05 / max(1, n.primary.sum())
    with np.load(ROOT / "clips.npz") as clips:
        for r in valid.itertuples(index=False):
            nom = n.iloc[r.rank - 1]
            p = f"t{r.rank}_"
            times = (clips[p + "time"] - nom.btjd) * 86400
            keep = (clips[p + "quality"] == 0) & clips[p + "in_data"]

            def measure(f, e, times=times, keep=keep):
                return photometry(times, keep & np.isfinite(f) & np.isfinite(e), f, e)

            sci = measure(clips[p + "net"], clips[p + "formal"])
            assert r.ok == (sci is not None)
            scores = clips[p + "scores"]
            assert len(scores) == r.supported_offsets and (np.diff(scores.astype(int)) >= 0).all()
            if not r.ok:
                assert not r.confirmed and not r.temporal
                continue
            for key, number in sci.items():
                same(number, getattr(r, key), 1e-6)
            control = []
            for j, (f, e) in enumerate(zip(clips[p + "net_ref"], clips[p + "err_ref"])):
                t = measure(f, e)
                if t is not None:
                    control.append(t["z"])
                    same(t["z"], getattr(r, f"comp{j + 1}"))
            flat = len(control) >= 2 and max(np.abs(control)) < 3.0
            assert flat == r.comparison_ok
            x, y, d = [clips[p + k] for k in ("dx", "dy", "diff")]
            near = x * x + y * y <= 9.0
            peak = np.argmax(np.where(near, d, -np.inf))
            mask = (
                near
                & ((x - x[peak]) ** 2 + (y - y[peak]) ** 2 <= 2.25)
                & (d >= d[peak] / 2)
                & (d > 0)
            )
            center = np.nan
            if mask.any():
                center = np.linalg.norm(
                    np.average(np.array([x[mask], y[mask]]), axis=1, weights=d[mask])
                )
            same(r.centroid, center)
            tick = int(np.rint(np.clip(r.score, -32, 32) * 1000))
            assert (scores > tick).sum() <= r.above <= (scores >= tick).sum()
            assert r.above >= 1
            timing = sci["score"] >= 5 and sci["depth"] >= 0.35 * nom.loss
            assert timing == r.temporal
            assert r.confirmed == (
                timing and flat and center <= 1 and r.above <= limit * len(scores)
            )
            same(limit, r.rank_limit)
    assert len(inj) == 6 * len(valid)
    out = read("outcomes")
    assert np.array_equal(out.oid, n.oid)
    assert np.array_equal(out.loc[out.status == "supported", "rank"], valid.loc[valid.ok, "rank"])
    same(out.loc[out.status == "supported", "sigma"], (valid.err / valid.normal)[valid.ok])
    same(
        out.loc[out.status == "supported", "upper_rank"],
        (valid.above / valid.supported_offsets)[valid.ok],
    )
    # A deliberately lower-order ephemeris check. Linear interpolation of
    # the 2-hour JPL spacecraft samples is enough to check the scale and sign.
    with np.load(ROOT.parents[1] / "footprints" / "trajectory.npz") as data:
        state = data["state"]
    site = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    utc = Time(n.obsjd.to_numpy(), 15.0 / 86400.0, scale="utc", format="jd", location=site)
    earth = get_body_barycentric("earth", utc).xyz.to_value("au")
    location = earth + site.get_gcrs_posvel(utc)[0].xyz.to_value("au")
    t = utc.tdb.jd - 2457000 + out.tess_lag_s.values / 86400
    sc = np.array([np.interp(t, state[:, 0], state[:, k]) for k in (1, 2, 3)])
    shift = (sc - location).T * 149597870.7
    radial = np.sum(shift * directions(n), axis=1)
    transverse = np.sqrt(np.sum(shift**2, axis=1) - radial**2)
    assert max(abs(transverse - out.projected_km)) < 1500
    assert max(abs(out.tess_lag_s + radial / 299792.458)) < 0.005
    assert (inj.groupby("rank").n.nunique() == 1).all()
    assert (inj.n >= inj.flat).all() and (inj.flat >= inj.recovered).all()
    assert (
        np.diff(inj[["n", "significant", "temporal", "recovered"]].to_numpy(), axis=1) <= 0
    ).all()
    print(
        "TESS", len(valid), "movies,", valid.ok.sum(), "supported,", valid.confirmed.sum(), "pass."
    )


if __name__ == "__main__":
    space(ground())
