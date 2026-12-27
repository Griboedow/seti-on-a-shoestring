"""Offline check of the fixed 63-day late test without importing the reduction.

--zips also re-extracts photometry, masks, positions and difference stacks
from the three MAST archives in scratch. Neither mode makes requests or writes.
"""

import argparse
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.interpolate import CubicSpline

iers.conf.auto_download = False
BASE = Path(__file__).resolve().parent
CASES = {89: (35, 2), 97: (39, 4), 98: (40, 1)}
LABELS = ("small_plane", "small_median", "large_plane", "large_median")
STAR = 5480059965377428096
NEIGHBOR = 5480059965377427200


def near(x, y, atol=2e-6, rtol=0.0):
    np.testing.assert_allclose(x, y, atol=atol, rtol=rtol, equal_nan=True)


def sky_positions(center):
    q = pd.read_csv(BASE.parent / "sky" / "ranked.csv").set_index("source_id").loc[STAR]
    b = (
        pd.read_csv(BASE.parent / "sky" / "nearby.csv")
        .set_index(["target", "source_id"])
        .loc[(STAR, NEIGHBOR)]
    )
    mag = (
        q.phot_g_mean_mag
        - 0.00522555 * q.bp_rp**3
        + 0.0891337 * q.bp_rp**2
        - 0.633923 * q.bp_rp
        + 0.0324473
    )
    rate = 10 ** ((20.44 - mag) / 2.5) * (1 - q.g_flux / q.base)
    years = Time(2457000, center, format="jd", scale="tdb").jyear - 2017.5

    def moved(s):
        return SkyCoord(
            (s.ra + years * s.pmra / (3.6e6 * np.cos(np.deg2rad(s.dec)))) * u.deg,
            (s.dec + years * s.pmdec / 3.6e6) * u.deg,
        )

    return rate, moved(q), moved(b)


def raw_check(meta, archive, position, xy, kernel, use):
    # Independently reduce the original ZIP and compare to retained columns.
    source = BASE / "scratch" / f"375033106_{meta.sector}.zip"
    with zipfile.ZipFile(source) as z:
        content = z.read(meta.product)
    assert hashlib.sha256(content).hexdigest() == meta.sha256
    with fits.open(io.BytesIO(content), memmap=False) as ff:
        primary, h = ff[0].header, ff[1].header
        assert (primary["SECTOR"], primary["CAMERA"], primary["CCD"]) == (meta.sector, 4, meta.ccd)
        assert h["TIMESYS"] == "TDB" and h["BJDREFI"] + h["BJDREFF"] == 2457000
        assert h["TUNIT2"] == "d" and h["TUNIT5"] == h["TUNIT6"] == "e-/s"
        near(h["TIMEDEL"] * 86400, 200.0)
        w = WCS(ff[2].header)
        px, py = w.world_to_pixel(SkyCoord(position))
        near([px, py], [[meta.x, meta.other_x], [meta.y, meta.other_y]])
        d = ff[1].data
        near(d["TIME"].astype(float) - d["TIMECORR"].astype(float), archive["obs"], 0.0)
        np.testing.assert_array_equal(d["QUALITY"], archive["quality"])
        f, e = d["FLUX"].astype(float), d["FLUX_ERR"].astype(float)
    ring = (abs(xy) > 3) & (abs(xy) <= 5.9)
    valid = np.isfinite(f) & np.isfinite(e) & (e > 0)
    np.testing.assert_array_equal(valid[:, ring | (abs(xy) <= 2.4)].all(axis=1), archive["valid"])
    f = f[use]
    e = e[use]
    ring_flux = f[:, ring]
    near(np.median(ring_flux, axis=1), archive["sky"])
    near(np.median(ring_flux - kernel[ring], axis=1), archive["sky_inj"])
    y = f - np.median(f, axis=0)
    ring_flux = y[:, ring]
    median = np.median(ring_flux, axis=1)
    near(median.astype("f4"), archive["med"], 0.0)
    near(np.median(ring_flux - kernel[ring], axis=1).astype("f4"), archive["med_inj"], 0.0)
    matrix = np.stack([np.ones_like(xy.real), xy.real, xy.imag], axis=-1)
    design = matrix[ring]
    left_inverse = np.linalg.solve(design.T @ design, design.T)
    for i, radius in enumerate([1.5, 2.0]):
        region = abs(xy) <= radius
        n = region.sum()
        w = matrix[region].sum(axis=0) @ left_inverse
        total = y[:, region].sum(axis=1)
        var = (e[:, region] ** 2).sum(axis=1)
        plane_var = np.sum((e[:, ring] * w) ** 2, axis=1)
        scalar_var = n * n * np.pi / (2 * len(w)) * np.median(e[:, ring] ** 2, axis=1)
        expected = np.column_stack([total - ring_flux @ w, total - n * median])
        near(expected, archive["values"][:, 2 * i : 2 * i + 2], 2e-6, 8e-8)
        sigma = np.column_stack([np.sqrt(var + plane_var), np.sqrt(var + scalar_var)])
        near(sigma, archive["errors"][:, 2 * i : 2 * i + 2], 2e-6, 8e-8)
    return y


def center_of_light(z, xy):
    p = abs(xy) <= 2.4
    weights = np.clip(z[p], 0, None)
    if np.sum(weights) <= 0:
        return complex(np.nan, np.nan)
    return np.average(xy[p], weights=weights)


def boxes(meta, arc, obs, use, xy, kernel, rows, pixels):
    time = obs[use]
    slots = np.arange(-300, 301)
    mid = meta.center + slots / 4
    slots = slots[(abs(slots) > 4) & (mid >= np.nanmin(obs)) & (mid <= np.nanmax(obs))]
    slots = np.sort(np.r_[slots, 0])
    np.testing.assert_array_equal(slots, arc["slots"])
    assert set(rows.slot) == set(slots)
    ring = (abs(xy) > 3) & (abs(xy) <= 5.9)
    design = np.stack([np.ones_like(xy.real), xy.real, xy.imag], axis=-1)
    a = design[ring]

    def sky_flat(image):
        coeff = np.linalg.solve(a.T @ a, a.T @ image[ring])
        return image - np.einsum("ijk,k->ij", design, coeff)

    shadow = sky_flat(kernel)
    comparison = complex(meta.other_x - meta.x, meta.other_y - meta.y)
    result = []
    for j, k in enumerate(slots):
        moment = meta.center + k / 4
        hour = (time - moment) * 24
        l = np.flatnonzero((-12 <= hour) & (hour <= -4))
        r = np.flatnonzero((4 <= hour) & (hour <= 12))
        b = np.flatnonzero(abs(hour) <= 2)
        q = rows[rows.slot == k]
        assert q.total.eq(np.sum(abs(obs - moment) <= 1 / 12)).all()
        assert q.n.eq(len(b)).all() and q.before.eq(len(l)).all() and q.after.eq(len(r)).all()
        near(q.center, moment)
        if min(len(b), len(l), len(r)) < 36:
            assert len(q) == 1 and not q.covered.any() and np.isnan(arc["stacks"][j]).all()
            continue
        assert len(q) == 2 and q.covered.all() and q.injected.nunique() == 2
        if pixels is not None:
            stack = (pixels[l].mean(axis=0) + pixels[r].mean(axis=0)) / 2 - pixels[b].mean(axis=0)
            region = ring | (abs(xy) <= 2.4)
            near(stack[region], arc["stacks"][j][region], 2e-6, 8e-8)
        groups = [l, r]
        series = arc["values"]
        flanks = [series[side] for side in groups]
        residual = np.vstack([side - np.median(side, axis=0) for side in flanks])
        robust = np.median(abs(residual - np.median(residual, axis=0)), axis=0) * 1.4826
        sigma = np.maximum(robust, np.median(arc["errors"][np.r_[l, r]], axis=0))
        for row in q.to_dict("records"):
            add = row["injected"]
            suffix = "_inj" if add else ""
            sky = np.median(arc["sky" + suffix][b])
            delta = abs(sky - np.mean([np.median(arc["sky"][side]) for side in groups]))
            near([row["sky"], row["sky_delta"]], [sky, delta])
            test = series[b].copy()
            if add:
                sky_change = arc["med_inj"][b] - arc["med"][b]
                for i, rad in enumerate((1.5, 2.0)):
                    m = abs(xy) <= rad
                    test[:, 2 * i] -= shadow[m].sum()
                    test[:, 2 * i + 1] -= kernel[m].sum() + m.sum() * sky_change
            margins = [side.mean(axis=0) - test.mean(axis=0) for side in flanks]
            strength = np.minimum.reduce(
                [
                    m / sigma * np.sqrt(len(b) * len(side) / (len(b) + len(side)))
                    for m, side in zip(margins, flanks)
                ]
            )
            loss = np.mean(margins, axis=0)
            near(loss, [row[name + "_loss"] for name in LABELS])
            near(strength, [row[name + "_z"] for name in LABELS])
            near(min(strength), row["score"])
            expected = kernel[abs(xy) <= 2].sum()
            near(expected, row["expected"])
            near(loss[2] / expected, row["ratio"])
            z = arc["stacks"][j] + add * kernel
            ref = np.mean([arc["med"][side].mean() for side in groups])
            located = True
            for tag, diff in [
                ("plane", sky_flat(z)),
                ("median", z - ref + arc["med" + suffix][b].mean()),
            ]:
                pos = center_of_light(diff, xy)
                if np.isfinite(pos):
                    distances = abs(pos), abs(pos - comparison)
                    near([pos.real + meta.x, pos.imag + meta.y], [row[tag + "_x"], row[tag + "_y"]])
                    near(distances, [row[tag + "_offset"], row[tag + "_neighbor"]])
                    located &= distances[0] <= 0.45 and distances[0] < distances[1]
                else:
                    located = False
            assert row["location"] == located
            assert row["depth"] == (0.4 <= loss[2] / expected <= 1.6)
            result.append(row)
    samples = pd.DataFrame(result)
    controls = samples[(samples.slot != 0) & ~samples.injected]
    assert len(controls) >= 40
    lower = np.median(controls.sky)
    delta = np.percentile(controls.sky_delta, 75)
    for z in samples.itertuples():
        assert z.controls == len(controls)
        upper = np.mean(controls.score.to_numpy() >= z.score - 1e-10)
        near([z.level_limit, z.change_limit, z.upper], [lower, delta, upper])
        assert z.quiet == (z.sky <= lower and z.sky_delta <= delta)
        assert z.timed == (z.score >= 5 and upper <= 0.01)
        assert z.image == (z.location and z.timed and z.depth)
        assert z.passed == (z.quiet and z.image)
    return samples


def verify(use_zips):
    assert (
        hashlib.sha256((BASE / "plan.md").read_bytes()).hexdigest()
        == "8e26dfb0a01c6bcd505325e4c6ea5dd0f95edb4cb251b471ad14e67f912684f4"
    )
    frozen = pd.read_csv(BASE.parent / "south" / "locked.csv")
    f = frozen[frozen.sign == 1].iloc[0]
    near([f.epoch, f.period, f.width], [1507.059724, 63.35392571956558, 1 / 6], 1e-12)
    geometry = pd.read_csv(BASE / "geometry.csv")
    assert set(geometry.sector) == set(range(87, 99))
    assert geometry.loc[geometry.cycle > 0, "sector"].tolist() == [89, 91, 97, 98]
    assert geometry.loc[(geometry.cycle > 0) & geometry.on_chip, "sector"].tolist() == list(CASES)
    assert geometry.loc[geometry.cycle > 0, "cycle"].tolist() == [35, 36, 39, 40]
    table = pd.read_csv(BASE / "files.csv")
    result = pd.read_csv(BASE / "trials.csv.gz")
    pred = pd.read_csv(BASE / "predictions.csv", dtype={"upper": float})
    power = pd.read_csv(BASE / "power.csv")
    pd.testing.assert_frame_equal(
        pred, result[(result.slot == 0) & ~result.injected].reset_index(drop=True)
    )
    assert set(table.sector) == set(CASES) and len(table) == 3
    with np.load(BASE.parents[1] / "footprints" / "trajectory.npz", allow_pickle=False) as archive:
        state = archive["state"]
    orbit = CubicSpline(state[:, 0], state[:, 1:4], extrapolate=False)
    with np.load(BASE / "measurements.npz", allow_pickle=False) as archive:
        for meta in table.itertuples():
            assert meta.camera == 4 and (meta.cycle, meta.ccd) == CASES[meta.sector]
            near(meta.center, f.epoch + f.period * meta.cycle, 1e-10)
            rate, coord, neighbor = sky_positions(meta.center)
            near(rate, meta.rate)
            prefix = f"s{meta.sector}_"
            raw = {k[len(prefix) :]: archive[k] for k in archive.files if k.startswith(prefix)}
            arc = {k: v.astype(float) for k, v in raw.items()}
            t0 = arc["obs"]
            obs = t0 + (orbit(t0) @ coord.cartesian.xyz.value) * 499.004783836 / 86400
            near(obs * 86400, arc["bjd"] * 86400, 0.01)
            select = np.isfinite(obs) & (arc["quality"] == 0) & raw["valid"]
            assert meta.total == len(obs) and meta.usable == sum(select)
            assert (
                meta.flagged == sum(arc["quality"] != 0) and meta.missing_time == meta.invalid == 0
            )
            y, x = np.indices((13, 13))
            xy = (x - meta.x) + 1j * (y - meta.y)
            kernel = np.exp(-(abs(xy) ** 2) / (2 * 0.9**2))
            kernel *= rate / kernel.sum()
            pix = raw_check(meta, arc, [coord, neighbor], xy, kernel, select) if use_zips else None
            tested = boxes(
                meta, arc, obs, select, xy, kernel, result[result.sector == meta.sector], pix
            )
            for injected in (False, True):
                group = tested[(tested.slot != 0) & (tested.injected == injected)]
                given = power[(power.sector == meta.sector) & (power.injected == injected)].iloc[0]
                near(
                    [
                        len(group),
                        group.timed.sum(),
                        group.image.sum(),
                        group.quiet.sum(),
                        group.passed.sum(),
                    ],
                    [given.windows, given.timed, given.localized, given.quiet, given.passed],
                    0.0,
                )
    assert pred.passed.tolist() == [False, False, True] and pred.image.all()
    print(
        pred[["sector", "n", "score", "sky", "level_limit", "controls", "passed"]]
        .round(4)
        .to_string(index=False)
    )
    print("All checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zips", action="store_true")
    verify(parser.parse_args().zips)
