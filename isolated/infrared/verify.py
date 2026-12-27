"""Recompute the polar survey decisions from the shipped tables, with no network or pipeline imports."""

import hashlib
import sys
from pathlib import Path

import erfa
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
TOL = 8e-8
GATES = ("no_match", "ambiguous", "saturated", "solar", "quality", "clean", "suspect")
WINDOWS = (0.0, -0.25, 0.25, -0.5, 0.5, -1.0, 1.0, -2.0, 2.0)
RULES = {
    "deep": (1, 0.12, 4, 0.08, 2.5),
    "weak": (1, 0.08, 3, 0.05, 2),
    "bright": (-1, 0.12, 4, 0.08, 2.5),
}


def table(name):
    return pd.read_csv(
        ROOT / name, dtype={"scan_id": str, "cc_flags": str, "moon_masked": str, "var_flg": str}
    )


def close(a, b, epsilon=TOL):
    np.testing.assert_allclose(a, b, atol=epsilon, rtol=0.0, equal_nan=True)


def hashes():
    manifest = ROOT / "predictions.sha256"
    expected = "cf127ced65f59c0d5ddc0f7630e9350d063d22f323cde27f148bd8e0475afcd4"
    assert hashlib.sha256(manifest.read_bytes()).hexdigest() == expected
    for line in manifest.read_text().splitlines():
        value, name = line.split()
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == value, name


def coords(g):
    return SkyCoord(g.ra.to_numpy(), g.dec.to_numpy(), unit="deg")


def sample():
    assignments = table("assignments.csv.gz")
    sky = table("gaia.csv.gz")
    stars = table("stars.csv.gz")
    roster = table("inventory.csv")
    assert len(assignments) == assignments.groupby(["sector", "tic"]).ngroups
    assert assignments.sector.between(1, 81).all() and assignments.tmag.between(8.7, 13.7).all()
    counts = assignments.tic.value_counts()
    assert (counts >= 4).all() and (assignments.tic.map(counts) == assignments.sectors).all()
    assert np.abs(assignments.lat).between(80, 89.5).all()
    unique = assignments.drop_duplicates("tic").set_index("tic")
    close(coords(unique).barycentrictrueecliptic.lat.degree, unique.lat)
    source = coords(sky)
    near = source.separation(coords(unique.loc[sky.tic])).arcsec <= 1.2
    ids = sky[near]
    ids = ids[~ids.tic.duplicated(keep=False) & ~ids.source_id.duplicated(keep=False)]
    chosen = ids[
        (ids.parallax_over_error >= 3)
        & (ids.ruwe < 1.6)
        & (ids.pmra**2 + ids.pmdec**2 < 250**2)
        & (ids.phot_variable_flag != "VARIABLE")
    ].set_index("tic")
    assert (
        len(chosen) == len(stars)
        and (chosen.loc[stars.tic].source_id.values == stars.source_id.values).all()
    )
    for col in [
        "ra",
        "dec",
        "pmra",
        "pmdec",
        "parallax",
        "phot_g_mean_mag",
        "ruwe",
        "parallax_over_error",
    ]:
        close(stars[col], chosen.loc[stars.tic][col].values)
    possible = sky[sky.tic.isin(chosen.index)]
    center = chosen.loc[possible.tic]
    within = coords(possible).separation(coords(center)).arcsec <= 8.0
    close_ids = possible[
        within
        & (possible.source_id.values != center.source_id.values)
        & (possible.phot_g_mean_mag.values <= center.phot_g_mean_mag.values + 3)
    ].tic
    assert (stars.near == stars.tic.isin(close_ids)).all()
    close(stars.sectors, counts.loc[stars.tic])
    close(stars.tmag, unique.loc[stars.tic].tmag)
    close(stars.score, stars.sectors / np.exp(0.4 * abs(stars.tmag - 11)))
    assert (stars["rank"].values == np.arange(1, len(stars) + 1)).all()
    assert stars.sort_values(["near", "score", "tic"], ascending=[True, False, True]).tic.equals(
        stars.tic
    )
    assert (
        roster.tic.is_unique
        and (stars.set_index("tic").loc[roster.tic]["rank"].values == roster["rank"].values).all()
    )
    clocks = assignments[assignments.tic.isin(roster.tic)].merge(table("times.csv"), on="sector")
    return stars.set_index("tic"), roster.set_index("tic"), clocks


def association(g, s, windows):
    mjd = g.mjd.values - np.where(g.mjd < 57196.47882488, 1.57, 0.57) / 86400
    t = Time(mjd, format="mjd", scale="utc").tdb
    # Direct ERFA barycentric Earth vector and an orthonormal sky triad.
    earth = erfa.epv00(t.jd1, t.jd2)[1]["p"]
    direction = SkyCoord(s.ra, s.dec, unit="deg").cartesian.xyz.value
    east = np.cross([0, 0, 1], direction)
    east /= np.linalg.norm(east)
    north = np.cross(direction, east)
    yrs = (mjd - 57388.5) / 365.25  # J2016.0
    col = (yrs * s.pmra - s.parallax * (earth @ east)) * 1e-3
    row = (yrs * s.pmdec - s.parallax * (earth @ north)) * 1e-3
    center = SkyCoord(
        (s.ra + col / 3600 / np.cos(np.deg2rad(s.dec))) * u.deg, (s.dec + row / 3600) * u.deg
    )
    distance = coords(g).separation(center).arcsec
    g = g.copy()
    g["separation"] = distance
    g["btjd"] = (t.jd1 - 2457000) + t.jd2 + (earth @ direction) * 499.004783836 / 86400
    g["sector"] = 0
    for r in windows.itertuples():
        g.loc[(mjd >= r.start) & (mjd <= r.end), "sector"] = r.sector
    g["match"] = distance <= 1.5
    n = g.groupby(["scan_id", "frame_num"]).match.transform("sum")
    g["category"] = "clean"
    g.loc[
        (g.cc_flags != "0000")
        | (g.moon_masked != "00")
        | (g.qual_frame == 0)
        | (g.nb != 1)
        | (g.w1rchi2 > 10)
        | (g.w2rchi2 > 10),
        "category",
    ] = "suspect"
    valid = np.isfinite(g.w1mpro) & np.isfinite(g.w2mpro)
    for col in ("w1sigmpro", "w2sigmpro"):
        valid &= (g[col] > 0) & (g[col] <= 0.10)
    g.loc[~valid, "category"] = "quality"
    g.loc[g.sso_flg != 0, "category"] = "solar"
    g.loc[(g.w1sat != 0) | (g.w2sat != 0), "category"] = "saturated"
    g.loc[n > 1, "category"] = "ambiguous"
    g.loc[n == 0, "category"] = "no_match"
    return g[(n != 1) | g.match].drop_duplicates(["scan_id", "frame_num"]).reset_index(drop=True)


def triggers(x, y, sx, sy, screen):
    sign, a, b, c, d = RULES[screen]
    return (
        (sign * x >= np.maximum(a, b * sx))
        & (sign * y >= np.maximum(c, d * sy))
        & (abs(x - y) <= 0.12)
    )


def analyze(tic, s, raw, windows, summary, counts, power, tally):
    g = association(raw, s, windows)
    assert len(raw) == summary.rows and len(g) == summary.frames
    assert g.sector.ne(0).sum() == summary.scheduled_frames
    assert g.loc[g.sector > 0, "sector"].nunique() == summary.sectors_observed
    for name in GATES:
        assert (g.category == name).sum() == summary[name]
        assert ((g.category == name) & g.sector.ne(0)).sum() == summary[name + "_scheduled"]
    q = g[g.category.isin(["clean", "suspect"])].copy().reset_index(drop=True)
    clean = q.category.eq("clean").to_numpy()
    t = q.mjd.to_numpy()
    scheduled = q.sector.ne(0).to_numpy()
    ids, ix = np.unique(q.scan_id, return_inverse=True)
    assert len(ids) == summary.nscan and np.unique(ix[scheduled]).size == summary.scheduled_scans
    q["f1"] = np.power(10.0, -0.4 * q.w1mpro)
    q["f2"] = np.power(10.0, -0.4 * q.w2mpro)
    med = q[clean].groupby("scan_id")[["mjd", "f1", "f2"]].median()
    assert len(med) == summary.reference_scans
    if len(med) < 50:
        assert not summary.quiet
        return []
    cols = []
    normal = np.ones(len(med), bool)
    quiet = True
    for i in [1, 2]:
        curve = med[f"f{i}"]
        reference = np.median(curve)
        robust = 1.4826 * np.median(np.abs(curve - reference)) / reference
        close(-2.5 * np.log10(reference), summary[f"w{i}"])
        close(robust, summary[f"scatter{i}"])
        normal &= abs(curve - reference) <= 0.08 * reference
        quiet &= robust <= [0.04, 0.06][i - 1]
        scale = (q[f"f{i}"] / reference).to_numpy()
        err = np.maximum(
            max(0.018, robust), scale * np.log(10) / 2.5 * q[f"w{i}sigmpro"].to_numpy()
        )
        cols.append((1 - scale, err))
    assert quiet == summary.quiet
    if not quiet:
        return []
    (x, sx), (y, sy) = cols
    ref = med[normal]
    # Count available anchors, removing the current scan if it has a stable median.
    stamp = np.sort(ref.mjd.to_numpy())
    own = ref.mjd.reindex(q.scan_id).values
    difference = own - t
    left = (
        np.searchsorted(stamp, t)
        - np.searchsorted(stamp, t - 1)
        - ((difference >= -1) & (difference < 0))
    )
    right = (
        np.searchsorted(stamp, t + 1, side="right")
        - np.searchsorted(stamp, t, side="right")
        - ((difference > 0) & (difference <= 1))
    )
    valid = (left > 0) & (right > 0)
    found = []
    for screen in RULES:
        count = counts.loc[(tic, screen)]
        mask = triggers(x, y, sx, sy, screen)
        scans = np.unique(ix[mask])
        assert mask.sum() == count.trigger_frames and len(scans) == count.trigger_scans
        assert len(np.unique(ix[mask & scheduled])) == count.scheduled_trigger_scans
        assert (len(scans) == 1) == count.only_scan
        if screen == "deep":
            original = scans
            for quality in ["clean", "frame_zero", "other_suspect"]:
                idx = {
                    "clean": clean,
                    "frame_zero": q.qual_frame.eq(0).values,
                    "other_suspect": ~clean & q.qual_frame.ne(0).values,
                }[quality]
                tally.append(
                    [
                        tic,
                        quality,
                        idx.sum(),
                        mask[idx].sum(),
                        (scheduled & idx).sum(),
                        (scheduled & idx & mask).sum(),
                    ]
                )
        if len(scans) != 1:
            continue
        sign = RULES[screen][0]
        no_conflict = np.min(sign * x[ix == scans[0]]) >= 0.05
        assert no_conflict == count.no_conflict
        if not no_conflict:
            continue
        suspect = not np.any(mask & clean)
        i = np.argmax(np.where(mask, sign * x, -np.inf))
        assert (
            count.suspect == suspect
            and count.scheduled == scheduled[i]
            and count.bracketed == valid[i]
        )
        if not valid[i] or not scheduled[i] or (screen != "deep" and not suspect):
            continue
        f = q.iloc[i]
        typ = ("suspect" if suspect else "clean") if screen == "deep" else screen
        delta = ref.loc[ref.index != f.scan_id, "mjd"].values - f.mjd
        found.append(
            {
                "tic": tic,
                "kind": typ,
                "source_id": s.source_id,
                "rank": s["rank"],
                "sector": f.sector,
                "scan_id": f.scan_id,
                "frame_num": f.frame_num,
                "btjd": f.btjd,
                "mjd": f.mjd,
                "ra": f.ra,
                "dec": f.dec,
                "separation": f.separation,
                "loss1": x[i],
                "loss2": y[i],
                "sig1": x[i] / sx[i],
                "sig2": y[i] / sy[i],
                "cc_flags": f.cc_flags,
                "moon_masked": f.moon_masked,
                "qual_frame": f.qual_frame,
                "nb": f.nb,
                "w1rchi2": f.w1rchi2,
                "w2rchi2": f.w2rchi2,
                "before": -delta[delta < 0].max(),
                "after": delta[delta > 0].min(),
                "near": s.near,
                "tmag": s.tmag,
                "w1": summary.w1,
                "w2": summary.w2,
            }
        )
    # Inject the one frame group selected, leaving all other trigger groups in place.
    active = set(ix[scheduled])
    reference_ids = set(ix[clean])
    alone = (
        set(range(len(ids)))
        if not len(original)
        else (set(original) if len(original) == 1 else set())
    )
    for depth in [0, 0.15, 0.30, -0.30]:
        u, v = x + (1 - x) * depth, y + (1 - y) * depth
        passed = triggers(u, v, sx, sy, "deep")
        strong = set(ix[passed & scheduled])
        best = {}
        for j in np.flatnonzero(passed):
            k = ix[j]
            if k not in best or u[j] > u[best[k]]:
                best[k] = j
        anchored = {k for k, j in best.items() if valid[j] and scheduled[j]}
        isolated = (anchored & alone) - set(ix[u < 0.05])
        for category, subset in [
            ("clean", active & reference_ids),
            ("suspect", active - reference_ids),
        ]:
            r = power.loc[(tic, category, depth)]
            assert (len(subset), len(strong & subset), len(isolated & subset)) == (
                r.trials,
                r.detected,
                r.isolated,
            )
    return found


def infrared(stars, inventory, clocks):
    source = table("infrared.csv.gz")
    summary = table("summary.csv").set_index("tic")
    counts = table("counts.csv").set_index(["tic", "screen"])
    recovery = table("ir_power.csv").set_index(["tic", "category", "injected"])
    assert set(source.tic) == set(summary.index) == set(inventory.index[inventory.rows > 0])
    assert len(counts) == 3 * summary.quiet.sum() and len(recovery) == 8 * summary.quiet.sum()
    assert not counts.index.has_duplicates and not recovery.index.has_duplicates
    rows = []
    tally = []
    by_tic = clocks.groupby("tic")
    for tic, g in source.groupby("tic"):
        assert inventory.loc[tic].rows == len(g)
        rows.extend(
            analyze(
                tic,
                stars.loc[tic],
                g,
                by_tic.get_group(tic),
                summary.loc[tic],
                counts,
                recovery,
                tally,
            )
        )
    pred = pd.DataFrame(rows)
    caps = {"suspect": 120, "clean": 60, "bright": 60, "weak": 60}
    chosen = []
    for typ, n in caps.items():
        ranking = pred.loc[(pred.kind == typ) & ~pred.tic.isin([r.tic for r in chosen])]
        ranking = sorted(ranking.itertuples(index=False), key=lambda r: (-abs(r.sig1), r.tic))
        chosen.extend(ranking[:n])
    for name, expected in [("candidates.csv", pred), ("forecast.csv", pd.DataFrame(chosen))]:
        actual = table(name).rename(columns={"class": "kind"})
        if name == "candidates.csv":
            actual = actual.sort_values(["kind", "tic"])
            expected = expected.sort_values(["kind", "tic"])
        for col in actual:
            if col in [
                "cc_flags",
                "moon_masked",
                "kind",
                "scan_id",
                "tic",
                "source_id",
                "rank",
                "near",
            ]:
                assert actual[col].tolist() == expected[col].tolist(), col
            else:
                close(actual[col], expected[col], 2e-5 if col == "separation" else TOL)
    dist = pd.DataFrame(
        tally, columns=["tic", "flag", "frames", "triggers", "scheduled", "trigger_in_schedule"]
    )
    for z in dist.itertuples():
        chk = summary.loc[z.tic]
        for attr, label in [
            ("frames", "frames"),
            ("triggers", "triggers"),
            ("in_schedule", "scheduled"),
            ("triggers_in_schedule", "trigger_in_schedule"),
        ]:
            assert chk[z.flag + "_" + attr] == getattr(z, label)
    print(dist.groupby("flag")[["frames", "triggers", "scheduled", "trigger_in_schedule"]].sum())
    print(f"{len(summary)} stars, {len(source)} rows, {len(chosen)} frozen optical tests")
    return table("forecast.csv")


def optical_row(g, meta, r, secs, offset, sign):
    assert r.category in ["suspect", "clean", "weak", "bright"]
    if meta.status != "ok":
        return meta.status, None
    if g.empty:
        return "no_cadence", None
    i = np.argmin(abs(secs - offset * 86400))
    dt = secs - offset * 86400
    if abs(dt[i]) > 60:
        return "no_cadence", None
    pt = g.iloc[i]
    assert pt.cadence == r.cadence and r.quality == pt.quality
    close(r.midpoint, pt.btjd)
    close(r.delta, dt[i], 2e-6)
    for k in ("column", "row", "background"):
        close(r[k], pt[k])
    cols = ["sap", "pdc", "esap", "epdc"]
    flux = g[cols].values
    ok = (g.quality == 0).values & ((flux > 0) & np.isfinite(flux)).all(axis=1)
    if not ok[i]:
        return "quality", None
    if not meta.crowding >= 0.75:
        return "crowded", None
    left = np.flatnonzero(ok & (dt >= -6 * 3600) & (dt <= -10 * 60))
    right = np.flatnonzero(ok & (dt >= 10 * 60) & (dt <= 6 * 3600))
    assert r.before == len(left) and r.after == len(right)
    if min(len(left), len(right)) < 20:
        return "baseline", None
    base = flux[np.r_[left, right], :2]
    middle = np.median(base, axis=0)
    sigma = 1.4826 * np.median(abs(base / middle - 1), axis=0)
    formal = flux[i, 2:] / middle
    err = np.maximum(np.maximum(formal, 0.001), sigma)
    current = flux[i, :2] / middle
    diff = 1 - current
    for key, expected in [
        ("loss", diff),
        ("sig", diff / err),
        ("error", err),
        ("baseline", middle),
        ("scatter", sigma),
    ]:
        close([r["sap_" + key], r["pdc_" + key]], expected)
    if (sigma > 0.02).any():
        return "noisy", None
    need = np.maximum(0.05, 5.0 * err)
    assert r.passed == np.all(diff * sign >= need)
    return "ok", (current, need, dt[i])


def optical(forecast):
    meta = table("files.csv").set_index("tic")
    raw = table("cadences.csv.gz")
    tests = table("tests.csv").set_index(["tic", "days"])
    control = table("controls.csv").set_index(["category", "window"])
    injected = table("templates.csv").set_index(["tic", "trial"])
    power = table("optical_power.csv").set_index(["category", "trial"])
    assert len(meta) == len(forecast) and set(meta.index) == set(forecast.tic)
    assert len(tests) == len(forecast) * 9 and len(injected) == len(forecast) * 7
    assert not tests.index.has_duplicates and not injected.index.has_duplicates
    assert not raw.duplicated(["tic", "cadence"]).any() and np.isfinite(raw.btjd.values).all()
    pos = table("assignments.csv.gz").set_index(["tic", "sector"])
    gaia = table("stars.csv.gz").set_index("tic")
    for f in forecast.to_dict("records"):
        tic = f["tic"]
        kind = f["class"]
        m = meta.loc[tic]
        g = raw[raw.tic == tic].reset_index(drop=True)
        assert f["sector"] == m.sector
        if m.status == "ok":
            orig = pos.loc[(tic, m.sector)]
            assert len(m.sha256) == 64 and m.n >= len(g)
            assert orig.camera == m.camera and orig.ccd == m.ccd
            # FITS gives a J2000 position. The sector rosters track later sky positions.
            s = gaia.loc[tic]
            assert m.equinox == 2000 and np.hypot(m.pmra - s.pmra, m.pmdec - s.pmdec) < 2.0
            bearing = np.arctan2(-s.pmra, -s.pmdec) * u.rad
            distance = np.hypot(s.pmra, s.pmdec) * 16 * u.mas
            j2000 = SkyCoord(s.ra, s.dec, unit="deg").directional_offset_by(bearing, distance)
            sep = j2000.separation(SkyCoord(m.ra, m.dec, unit="deg")).arcsec
            assert sep < 0.1
        else:
            assert g.empty
        seconds = (g.btjd.values - f["btjd"]) * 86400
        assert (
            np.min([abs(seconds - day * 86400) for day in WINDOWS], axis=0) < 0.251 * 86400
        ).all()
        for day in WINDOWS:
            r = tests.loc[(tic, day)]
            assert r.category == kind
            status, values = optical_row(g, m, r, seconds, day, -1 if kind == "bright" else 1)
            assert r.status == status and (status == "ok") == r.supported
            if status != "ok":
                assert not r.passed
            if day != 0:
                continue
            for name, duration, depth in [("zero", 0, 0.0)] + [
                (k + str(s), s, d)
                for k, d in [("dip", 0.2), ("rise", -0.2)]
                for s in (10, 120, 600)
            ]:
                z = injected.loc[(tic, name)]
                assert r.supported == z.supported and z.category == kind
                if not z.supported:
                    assert not z.passed
                    continue
                flux, threshold, delay = values
                width = max(0.0, min(120, duration, 60 + duration / 2 - abs(delay)))
                expected = (1.0 - flux) + flux * depth * width * m.crowding / 120.0
                assert z.passed == np.all(expected >= threshold)
    for (typ, slot), v in control.iterrows():
        g = tests.reset_index()
        g = g[(g.category == typ) & ((g.days == 0) == (slot == "on"))]
        assert [
            len(g),
            sum(g.supported),
            g.tic[g.supported].nunique(),
            sum(g.passed),
            g.tic[g.passed].nunique(),
        ] == [v.forecast, v.supported, v.unique_supported, v.passes, v.stars_with_pass]
    for (typ, name), v in power.iterrows():
        z = injected.reset_index()
        z = z[(z.category == typ) & (z.trial == name)]
        assert [len(z), sum(z.supported), sum(z.passed)] == [v.stars, v.supported, v.passed]
    assert (len(control), len(power)) == (
        forecast["class"].nunique() * 2,
        forecast["class"].nunique() * 7,
    )
    print(control.to_string())


def context(forecast):
    f = forecast.set_index("tic")
    near = table("nearby.csv")
    frames = table("exposures.csv")
    q = table("context_queries.csv")
    assert set(q.stage) == {"allwise_p3as_psd", "varwisepure", "varwiseext"}
    assert set(near.tic) <= set(f.index) and (near.arcsec <= 10.01).all()
    for r in q.itertuples():
        assert r.inputs == len(f)
        assert (near.catalog == r.stage).sum() == (r.rows if r.status == "ok" else 0)
    adjacent = table("adjacent.csv")
    assert not adjacent.duplicated(["tic", "frame_num"]).any()
    for r in adjacent.itertuples():
        v = f.loc[r.tic]
        assert v.scan_id == r.scan_id and 1 <= abs(v.frame_num - r.frame_num) <= 20
    # Check the image metadata contrast reported for the six flagged dips.
    main = f.index[f["class"] == "suspect"]
    suspect = frames[frames.tic.isin(main)]
    comparison = adjacent[adjacent.tic.isin(main) & (adjacent.qual_frame > 0)]
    assert len(suspect) == 6 and (suspect.qi_fact == 0).all()
    assert len(comparison) == 99 and comparison.tic.nunique() == 5
    assert min(suspect.noisepix) > max(comparison.noisepix)
    assert (near.catalog == "allwise_p3as_psd").all() and set(near.tic) == set(f.index)
    assert len(near) == len(f) and max(near.arcsec) < 0.09
    assert set(near.loc[near.cc_flags != "0000", "tic"]) == {300651835}
    for r in frames.itertuples():
        v = f.loc[r.tic]
        assert (r.scan_id, r.frame_num, r.qual_frame) == (v.scan_id, v.frame_num, v.qual_frame)
        close(r.mjd, v.mjd, 1e-5)


if __name__ == "__main__":
    hashes()
    pred = infrared(*sample())
    if "--infrared-only" not in sys.argv:
        optical(pred)
        context(pred)
    print("Checks passed.")
