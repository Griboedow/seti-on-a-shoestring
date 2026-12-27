"""Audit both windows and the equal-frame diagnostic without network access.

Use the bundled 21×21 cubes or add --zips to replay the original 16 MAST
TESScut archives in scratch/s{sector}_{source_id}.zip. Only ZIP mode can
prove the saved windows have not dropped any required exposures. The score
replay uses the independent normal-equation solver in sky/independent.py.
The final diagnostic is also checked against equal.recount().
"""

import argparse
import sys
from hashlib import sha256
from pathlib import Path

import equal
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
SKY = HERE.parent / "sky"
sys.path.insert(0, str(SKY))
from independent import Movie, archive_zip, close, verify_model

SHIFTS = range(-10, 11, 2)


def population():
    assert (
        sha256((HERE / "ranked.csv").read_bytes()).hexdigest()
        == "83337b2b9852e10f3f77245c55efbb420c0af64352d2f7a36290f6926129314e"
    )
    assert (
        sha256((HERE / "names.csv").read_bytes()).hexdigest()
        == "3604c79b6f6763c504bf25b617c60b96cb86f8c77d2bcc703c7559ba91890d14"
    )
    ranks = pd.read_csv(HERE / "ranked.csv")
    assert len(ranks) == 16 and ranks.source_id.is_unique
    assert (ranks.phot_variable_flag == "VARIABLE").all()
    assert (ranks.phot_variable_best_class == "ECL").sum() == 2
    coverage = pd.concat(
        [
            pd.read_csv(SKY / "coverage.csv"),
            pd.read_csv(HERE.parent / "january/coverage.csv").query('sample=="region"'),
        ]
    )
    fields = ["source_id", "transit_id"]
    eligible = coverage[coverage.on_chip].merge(
        pd.read_csv(SKY / "selection.csv"), on=fields, validate="1:1"
    )
    alt = eligible[~eligible.suitable].set_index("source_id")
    assert len(alt) == 16 and alt.miss.sum() == 2
    for r in ranks.itertuples():
        assert alt.loc[r.source_id, "transit_id"] == r.transit_id
        assert alt.loc[r.source_id, "sector"] == r.sector and r.dip_both
        close(1 - r.g_flux / r.base, r.g_loss)
    return ranks


def prediction(r, spline):
    gt = Time(2455197.5, r.g_obs_time, format="jd", scale="tcb").tdb
    close(gt.jd - 2457000, r.bjd, 1e-8)
    coord = SkyCoord(r.ra, r.dec, unit="deg").directional_offset_by(
        np.arctan2(r.pmra, r.pmdec) * u.rad,
        (gt.jyear - r.ref_epoch) * np.hypot(r.pmra, r.pmdec) * u.mas,
    )
    assert coord.separation(SkyCoord(r.ra_now, r.dec_now, unit="deg")).arcsec < 0.001
    bjd = gt.jd1 - 2457000 + gt.jd2
    clock = bjd
    for _ in range(5):
        clock = bjd - np.dot(spline(clock), coord.cartesian.xyz.value) * 499.004783836 / 86400
    close((clock - r.tdb) * 86400, 0, 0.001)
    return coord, clock


def short_neighbors(m, center):
    indices = np.flatnonzero(np.isfinite(m.time))
    k = np.searchsorted(indices, center)
    return indices[max(0, k - 6) : k], indices[k + 1 : k + 7]


def movie(r, meta, coord, clock, zips):
    name = f"s{r.sector}_{r.source_id}"
    path = HERE / (name + ".npz")
    assert meta.sector == r.sector and sha256(path.read_bytes()).hexdigest() == meta.stored
    with np.load(path) as a:
        m = Movie(
            a["index"],
            a["t"],
            a["quality"],
            a["flux"].astype(float),
            a["err"].astype(float),
            a["x"].item(),
            a["y"].item(),
        )
    assert len(m.time) == meta.saved and len(m.index) == meta.saved
    assert m.flux.shape == m.err.shape == (meta.saved, 21, 21)
    assert np.all(np.diff(m.index) > 0) and np.all(np.diff(m.time) > 0)
    if not zips:
        return m
    path = HERE / "scratch" / (name + ".zip")
    assert sha256(path.read_bytes()).hexdigest() == meta.zip_sha256
    raw = archive_zip(HERE, r, coord)
    assert len(raw.time) == meta.n and np.all(np.diff(raw.time[np.isfinite(raw.time)]) > 0)
    close([raw.x, raw.y], [m.x, m.y], 2.0e-5)
    for k in ["quality", "flux", "err", "time"]:
        close(getattr(raw, k)[m.index], getattr(m, k), 0)
    wanted = set()
    for h in SHIFTS:
        lag = abs(raw.time - clock - h) * 24
        center = np.nanargmin(lag)
        before, after = short_neighbors(raw, center)
        wanted.update([*before, center, *after])
        wanted.update(np.flatnonzero((lag <= 20) & ((lag >= 10) | (lag <= 1) | (h == 0))))
    np.testing.assert_array_equal(sorted(wanted), m.index)
    return raw


def level(m, center, before, after, xy, valid, lag, kind, rate):
    # Independent check of the four-frame reference levels. These are
    # subtractions of raw flux and scalar backgrounds without a plane fit.
    inner = abs(xy) <= 2
    ring = (abs(xy) > 3) & (abs(xy) <= 9)
    sides = []
    for group in (before, after):
        dist = np.abs(lag - lag[center]) if kind == "short" else np.abs(np.abs(lag) - 15)
        frames = sorted(group, key=lambda j: dist[j])[:4]
        assert len(frames) == 4
        field = valid[frames] & valid[center] & ring
        assert field.sum(axis=(1, 2)).min() >= 100
        diff = m.flux[frames] - m.flux[center]
        sky = np.nanmedian(np.where(field, diff, np.nan), axis=(1, 2))
        sides.append(np.median(diff[:, inner].sum(1) - inner.sum() * sky) / rate)
    return sides


def models(r, m, clock, w, diagnostic):
    yy, xx = np.indices((21, 21))
    xy = (xx - m.x) + 1j * (yy - m.y)
    kernel = np.exp(-0.5 * (abs(xy) / 0.9) ** 2)
    mag = r.phot_g_mean_mag + np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], r.bp_rp)
    rate = r.g_loss * 10 ** (0.4 * (20.44 - mag))
    signal = kernel * rate / kernel.sum()
    expected = signal[abs(xy) <= 2].sum()
    valid = np.isfinite(m.flux) & np.isfinite(m.err) & (m.err > 0)
    clean = (m.quality == 0) & valid[:, abs(xy) <= 3].all(1) & np.isfinite(m.time)
    for h in SHIFTS:
        lag = (m.time - clock - h) * 24
        central = np.nanargmin(abs(lag))
        edge = 900 - abs(lag[central]) * 3600
        levels = []
        for kind in ("short", "long"):
            c = w.loc[(r.source_id, h, kind)]
            assert m.index[central] == c.nearest and c.sector == r.sector
            close(c.rate, rate)
            close(c.edge, edge, 1e-4)
            if c.status != "usable":
                assert not c.hit
            if edge < 0:
                assert c.status == ("no frame" if kind == "long" else "no covering exposure")
                continue
            if m.quality[central] != 0:
                assert c.status == ("quality" if kind == "long" else "invalid center")
                continue
            assert clean[central]
            if kind == "long":
                before = np.flatnonzero(clean & (lag <= -10) & (lag >= -20))
                after = np.flatnonzero(clean & (lag >= 10) & (lag <= 20))
                needed = 8
                close([len(before), len(after), m.index[central]], [c.before, c.after, c["index"]])
            else:
                usable = clean & (np.abs(lag - lag[central]) <= 3.5)
                early, late = short_neighbors(m, central)
                before, after = early[usable[early]], late[usable[late]]
                needed = 4
            if min(len(before), len(after)) < needed:
                assert c.status == "short baseline"
                continue
            assert c.status == "usable"
            mask = valid[np.r_[before, after]]
            flat = np.where(mask, m.flux[np.r_[before, after]], np.nan)
            template = np.median(flat, axis=0)
            gy, gx = np.gradient(template)
            design = np.stack(
                [np.ones((21, 21)), xy.real, xy.imag, template - np.nanmedian(template), gx, gy],
                axis=-1,
            )
            ok = np.isfinite(design).all(2) & valid[central]
            if kind == "short":
                ok &= mask.all(0)
            bg = (abs(xy) > 3) & (abs(xy) < 9.5) & ok
            neighbors = np.flatnonzero(
                clean
                & (abs(m.index - m.index[central]) == 1)
                & (abs(lag - lag[central]) <= 35 / 60)
            )
            results = [
                verify_model(
                    m,
                    before,
                    after,
                    central,
                    valid,
                    z,
                    template,
                    bg,
                    xy,
                    c,
                    signal,
                    pref,
                    {},
                    neighbors,
                )
                for z, pref in [(design, ""), (design[:, :, :3], "sky_")]
            ]
            if kind == "long":
                adj = max(np.min(results, axis=0), default=np.nan)
                close(adj, c.adjacent)
                close(expected, c.expected)
                close(c.loss / expected, c.ratio)
                assert c.depth_pass == (0.5 <= c.ratio <= 2.0)
            for suffix in ("", "40", "300", "1800"):
                assert c["pass" + suffix] == (
                    min(c["score" + suffix], c["sky_score" + suffix]) >= 5
                )
            assert c.hit == (
                c["pass"] and edge >= 3 and c.offset <= 1 and c.field_n >= 7 and c.field_hits < 2
            )
            if kind == "long":
                assert c.image_pass == (
                    c["pass"]
                    and c.offset <= 1
                    and c.field_n >= 7
                    and c.field_hits < 2
                    and c.adjacent >= 3
                )
            if edge >= 3:
                levels.append(level(m, central, before, after, xy, valid, lag, kind, expected))
        key = (r.source_id, h)
        assert (key in diagnostic.index) == (len(levels) == 2)
        if len(levels) == 2:
            check = diagnostic.loc[key]
            near, far = map(min, levels)
            close(
                [check.near_before, check.near_after, check.far_before, check.far_after],
                [*levels[0], *levels[1]],
            )
            close(
                [check.near, check.far, check.gain, check.expected],
                [near, far, far - near, expected],
            )
            assert check.recovered == (far - near >= 0.5)


def summary(ranks, w, diag):
    tab = pd.read_csv(HERE / "comparison.csv").set_index("source_id")
    assert tab.index.is_unique and set(tab.index) == set(ranks.source_id)
    for sid in ranks.source_id:

        def usable(h, k, sid=sid):
            x = w.loc[(sid, h, k)]
            return x.status == "usable" and x.edge >= 3

        def paired(h):
            return usable(h, "short") and usable(h, "long")

        long = [h for h in SHIFTS if h != 0 and usable(h, "long")]
        both = [h for h in long if paired(h)]

        def hits(controls, k, sid=sid):
            return sum(w.loc[(sid, h, k), "hit"] for h in controls)

        s = tab.loc[sid]
        c = w.loc[(sid, 0, "long")]
        assert s.paired == paired(0)
        assert s.long == c.hit and s.short == w.loc[(sid, 0, "short"), "hit"]
        assert s.controls == len(both) and s.long_valid_controls == len(long)
        assert s.long_controls == hits(both, "long") and s.short_controls == hits(both, "short")
        assert s.all_long_hits == hits(long, "long")
        assert s.strict == (
            c.hit and c.adjacent >= 3 and c.depth_pass and len(long) >= 5 and not s.all_long_hits
        )
    q = tab[tab.paired]
    assert (len(q), q.short.sum(), q.long.sum(), q.strict.sum()) == (13, 0, 11, 10)
    assert (
        tab.controls.sum(),
        q.controls.sum(),
        tab.long_controls.sum(),
        tab.short_controls.sum(),
    ) == (92, 79, 0, 0)
    print(
        "Paired centers: 13 of 16, short 0, long 11, strict 10. "
        "No hits in 92 paired controls (79 for those 13 centers)."
    )
    for kind in ("short", "long"):
        centers = w.xs((0, kind), level=("shift", "window")).loc[q.index]
        adds = [
            int((centers["pass" + sec].eq(True) & centers["pass"].eq(False)).sum())
            for sec in ("40", "300", "1800")
        ]
        print(f"Extra central two-model threshold crossings, {kind} (40, 300, 1800 s): {adds}")
    mid = diag.index.get_level_values("shift") == 0
    for use, label in [(mid, "centers"), (~mid, "controls")]:
        x = diag[use]
        print(
            f"Equal frame count, {label}: {x.recovered.sum()}/{len(x)} gains >=0.5, median {x.gain.median():.4f}"
        )


def run(zips=False):
    ranks = population()
    man = pd.read_csv(HERE / "files.csv").set_index("source_id")
    assert man.index.is_unique and set(man.index) == set(ranks.source_id)
    with np.load(HERE.parents[1] / "footprints/trajectory.npz") as z:
        x = z["state"]
    spline = CubicSpline(x[:, 0], x[:, 1:4], extrapolate=False)
    w = pd.read_csv(HERE / "windows.csv").set_index(["source_id", "shift", "window"])
    assert w.index.is_unique and set(w.index) == {
        (s, h, k) for s in ranks.source_id for h in SHIFTS for k in ("short", "long")
    }
    diag = pd.read_csv(HERE / "equal.csv").set_index(["source_id", "shift"])
    assert diag.index.is_unique and set(diag.index.get_level_values(0)) <= set(ranks.source_id)
    for r in ranks.itertuples():
        coord, clock = prediction(r, spline)
        m = movie(r, man.loc[r.source_id], coord, clock, zips)
        models(r, m, clock, w, diag)
    print(
        f"Checked {len(w)} windows from 16 {'original ZIP archives' if zips else 'bundled cubes'}."
    )
    recount = equal.recount().set_index(["source_id", "shift"])
    pd.testing.assert_frame_equal(diag.sort_index(), recount.sort_index(), rtol=0, atol=1.0e-9)
    summary(ranks, w, diag)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zips", action="store_true", help="Verify against original MAST ZIP files")
    run(**vars(cli.parse_args()))
