"""Offline recovery audit. Add --zips to verify the original 16 TESScut ZIPs.

Reconstruct the exact trial grid, nominal capacity, masks and both aperture scores
from the packed pixel data. Use piecewise quadrature for the injection, batched
normal equations for sky subtraction and independent integer counts.
"""

import argparse
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
SPANS = (10, 60, 120)
MODELS = [(0, 0.0, 0.0)] + [
    (d, p, a) for d in (2, 3, 4, 5, 6) for p in (0.0, 0.25) for a in (0.25, 1.0)
]
KEY = ["source_id", "shift"]
SETTINGS = ["days", "phase", "scale"]
FILE_HASH = "88c2faa3b5f2b7150ec8dda16c9f20c4863a7e149752621f3b2ef2d31009ae0a"


def same(x, y, tol=2e-6):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0, equal_nan=True)


def raw_zip(r, key, manifest, t, q, used, flux, err, x, y):
    path = OLD / "scratch" / (key + ".zip")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == manifest.zip_sha256
    with zipfile.ZipFile(path) as archive:
        name = next(
            name
            for name in archive.namelist()
            if name.endswith(".fits") and f"s{r.sector:04d}-{r.camera}-{r.ccd}" in name
        )
        with fits.open(io.BytesIO(archive.read(name))) as ff:
            head = ff[0].header
            assert (head["SECTOR"], head["CAMERA"], head["CCD"]) == (r.sector, r.camera, r.ccd)
            h = ff[1].header
            assert (
                h["TIMESYS"] == "TDB"
                and h["TIMEPIXR"] == 0.5
                and h["BJDREFI"] + h["BJDREFF"] == 2457000
            )
            same(h["TIMEDEL"] * 86400, 1800, 0.001)
            same(WCS(ff[2].header).all_world2pix([[r.ra_now, r.dec_now]], 0)[0], [x, y])
            d = ff[1].data
            same(d["TIME"].astype(float) - d["TIMECORR"].astype(float), t, 0)
            same(d["QUALITY"], q, 0)
            same(d["FLUX"][used], flux, 0)
            same(d["FLUX_ERR"][used], err, 0)


def movie(r, shifts, manifest, stats, raw):
    key = f"s{r.sector}_{r.source_id}"
    existing = OLD / (key + ".npz")
    assert hashlib.sha256(existing.read_bytes()).hexdigest() == manifest.stored
    direction = "south" if r.dec < 0 else "north"
    with np.load(existing) as old, np.load(ROOT / (direction + ".npz")) as extra:
        t = extra[key + "_t"]
        q = extra[key + "_q"]
        assert len(t) == manifest.n == stats.frames and stats.sector == manifest.sector == r.sector
        i, j = old["index"], extra[key + "_index"]
        same(old["t"], t[i], 0)
        same(old["quality"], q[i], 0)
        needed = set()
        for h in shifts:
            delta = abs(t - (r.tdb + h)) * 24
            needed.add(int(np.nanargmin(delta)))
            for gap in SPANS:
                needed.update(np.flatnonzero((gap <= delta) & (delta <= gap + 10)))
        np.testing.assert_array_equal(j, sorted(needed.difference(i)))
        assert (len(needed), len(needed.intersection(i)), len(j)) == (
            stats.required,
            stats.existing,
            stats.extra,
        )
        used = np.r_[i, j]
        x, y = old["x"].item(), old["y"].item()
        f, e = [
            np.concatenate((old[k], extra[key + "_" + k])).astype(float) for k in ("flux", "err")
        ]
    if raw:
        raw_zip(r, key, manifest, t, q, used, f, e, x, y)
    ygrid, xgrid = np.indices((21, 21))
    pos = (xgrid - x) + 1j * (ygrid - y)
    return t, q, used, f, e, pos


def trapezoid(lag, days, phase):
    if not days:
        return np.zeros(len(lag))
    width = 24 * days
    dt = lag - width * phase
    left, right = dt - 0.25, dt + 0.25
    knots = width * np.array([-0.5, -0.25, 0.25, 0.5])
    grid = np.column_stack((left, np.clip(knots, left[:, None], right[:, None]), right))
    heights = np.clip(2 - 4 * abs(grid) / width, 0, 1)
    return ((heights[:, 1:] + heights[:, :-1]) * np.diff(grid, axis=1)).sum(1)


def solve(images, err, template, design, region):
    """Fit all images together, with independent per-image clipping masks."""
    matrix = design[region]
    values = images - template
    diff = values[:, region]
    sigma = err[:, region]
    allowed = np.ones(diff.shape, bool)
    for it in range(3):
        assert np.all(allowed.sum(1) >= 50)
        weights = allowed / sigma**2
        lhs = matrix.T @ (weights[:, :, None] * matrix)
        rhs = (diff * weights) @ matrix
        fit = np.linalg.solve(lhs, rhs[:, :, None])[:, :, 0]
        if it < 2:
            z = (diff - fit @ matrix.T) / sigma
            center = np.nanmedian(np.where(allowed, z, np.nan), axis=1, keepdims=True)
            deviation = abs(z - center)
            scale = 1.4826 * np.nanmedian(
                np.where(allowed, deviation, np.nan), axis=1, keepdims=True
            )
            allowed = deviation <= 4 * np.maximum(scale, 1)
    residual = values - (fit @ design.reshape(-1, design.shape[-1]).T).reshape(images.shape)
    return residual, np.linalg.inv(lhs[0])


def measure(images, err, pos, nleft):
    r = abs(pos)
    template = np.median(images[1:], axis=0)
    dy, dx = np.gradient(template)
    matrix = np.stack(
        (np.ones_like(r), pos.real, pos.imag, template - np.nanmedian(template), dx, dy), axis=-1
    )
    good = np.isfinite(matrix).all(axis=2) & np.isfinite(images[0])
    sky = good & (r > 3) & (r < 9.5)
    ap = r <= 2
    assert good[ap].all() and sky.sum() >= 100
    scores = []
    for basis in [matrix, matrix[:, :, :3]]:
        res, cov = solve(images, err, template, basis, sky)

        def contrast(mask, res=res, basis=basis, cov=cov):
            counts = res[:, mask].sum(1)
            med1 = np.median(counts[1 : 1 + nleft])
            med2 = np.median(counts[1 + nleft :])
            deviation = np.r_[counts[1 : 1 + nleft] - med1, counts[1 + nleft :] - med2]
            scatter = 1.4826 * np.median(abs(deviation - np.median(deviation)))
            vector = basis[mask].sum(0)
            sigma = np.sqrt((err[0, mask] ** 2).sum() + vector @ cov @ vector)
            inflate = np.sqrt(1 + np.pi / (2 * min(nleft, len(counts) - 1 - nleft)))
            return (min(med1, med2) - counts[0]) / (inflate * max(scatter, sigma)), (
                med1 + med2
            ) / 2 - counts[0]

        score, loss = contrast(ap)
        scores.append(score)
        if basis.shape[2] == 6:
            large_loss = loss
            inner = r <= 2.4
            mass = np.maximum(0, (np.median(res[1:], axis=0) - res[0])[inner])
            offset = abs(np.dot(pos[inner], mass)) / mass.sum() if mass.sum() else np.nan
            checks = []
            for theta in np.linspace(0, 2 * np.pi, 8, endpoint=False):
                region = abs(pos - 7 * np.exp(theta * 1j)) <= 2
                if good[region].all():
                    checks.append(contrast(region)[0])
    return np.array(
        [min(scores), *scores, large_loss, offset, len(checks), sum(v >= 5 for v in checks)]
    )


def replay(r, shifts, m, coverage, tests, all_pixels):
    t, q, used, flux, err, pos = m
    assert np.all(np.diff(t[np.isfinite(t)]) > 0)
    flux[~(np.isfinite(err) & (err > 0) & np.isfinite(flux))] = np.nan
    center_ok = np.isfinite(flux[:, abs(pos) <= 3]).all(1)
    color = np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], r.bp_rp)
    rate = 10 ** (0.4 * (20.44 - r.phot_g_mean_mag - color)) * r.g_loss
    profile = np.exp(-0.5 * (abs(pos) / 0.9) ** 2)
    profile *= rate / profile.sum()
    statuses = ("edge", "gap", "quality", "pixels", "usable")
    n = 0
    for shift in shifts:
        lag = (t - (r.tdb + shift)) * 24
        center = np.nanargmin(abs(lag))
        mid = np.where(used == center)[0].item()
        assert q[center] == 0 and center_ok[mid]
        for gap in SPANS:
            key = (r.source_id, shift, gap)
            log = coverage.loc[key]
            assert log["index"] == center and log.sector == r.sector
            same(log.edge, 900 - abs(lag[center]) * 3600)
            assert log.edge >= 3
            group = tests.loc[key]
            status = []
            sides = []
            for sign, name in [(-1, "before"), (1, "after")]:
                d = sign * lag
                # Nominal slots backward/forward from the covering exposure.
                cap = np.arange(0.0, 150.0, 0.5) + d[center]
                cap = cap[(cap >= gap) & (cap <= gap + 10)]
                possible = np.searchsorted(cap, np.nanmax(d) + 0.001, side="right")
                raw = (d[used] >= gap) & (d[used] <= gap + 10)
                clean = raw & (q[used] == 0)
                final = np.where(clean & center_ok)[0]
                counts = [possible, raw.sum(), clean.sum(), len(final)]
                same(counts, [log[name + "_" + k] for k in ("possible", "raw", "clean", "used")])
                fail = next((k for k, count in enumerate(counts) if count < 8), 4)
                assert log[name + "_status"] == statuses[fail]
                status.append(fail)
                sides.append(final)
            assert log.status == statuses[min(status)]
            if min(status) < 4:
                assert not group.hit.any() and not group.fit.any()
                continue
            assert group.fit.all()
            rows = np.r_[mid, sides[0], sides[1]]
            nleft = len(sides[0])
            sample = lag[used[rows]]
            for (day, phase, scale), v in group.iterrows():
                weights = trapezoid(sample, day, phase)
                same(
                    [v.center, v.left, v.right],
                    [
                        weights[0],
                        np.median(weights[1 : nleft + 1]),
                        np.median(weights[nleft + 1 :]),
                    ],
                )
                expected = (
                    min(v.full, v.plane) >= 5
                    and v.offset <= 1
                    and v.field_n >= 7
                    and v.field_hits < 2
                )
                assert v.hit == expected
                same(v.score, min(v.full, v.plane))
                if all_pixels or (
                    shift == shifts[0]
                    and (day, phase, scale) in [(0, 0.0, 0.0), (2, 0.0, 1.0), (6, 0.25, 1.0)]
                ):
                    image = flux[rows] - scale * weights[:, None, None] * profile
                    result = measure(image, err[rows], pos, nleft)
                    same(
                        result,
                        [v.score, v.full, v.plane, v.loss, v.offset, v.field_n, v.field_hits],
                        2.0e-5,
                    )
                    n += 1
    return n


def summarize(controls, log, tests):
    counts = pd.read_csv(ROOT / "counts.csv").set_index([*SETTINGS, "hours"])
    assert counts.index.is_unique and set(counts.index) == {(*k, h) for k in MODELS for h in SPANS}
    paired = {s for s in controls if all(log.loc[(*s, h), "status"] == "usable" for h in SPANS)}
    older = pd.read_csv(OLD / "durations.csv").set_index([*KEY, "width", "phase"])
    for h in SPANS:
        available = {s for s in controls if log.loc[(*s, h), "status"] == "usable"}
        base = {s for s in controls if tests.loc[(*s, h, 0, 0.0, 0.0), "hit"]}
        for day, phase, scale in MODELS:
            ok = {s for s in controls if tests.loc[(*s, h, day, phase, scale), "hit"]}
            added = ok - base
            common = added.intersection(paired)
            row = counts.loc[(day, phase, scale, h)]
            same(
                [
                    row.trials,
                    row.usable,
                    row.fit,
                    row.hits,
                    row.new,
                    row.stars,
                    row.shared,
                    row.shared_new,
                    row.shared_stars,
                ],
                [
                    len(controls),
                    len(available),
                    len(available),
                    len(ok),
                    len(added),
                    len({i for i, _ in added}),
                    len(paired),
                    len(common),
                    len({i for i, _ in common}),
                ],
            )
            if h == 10 and (day == 0 or (day == 2 and scale == 1)):
                for s in controls:
                    old = older.loc[(*s, day * 24, phase)]
                    obs = tests.loc[(*s, h, day, phase, scale)]
                    assert old.long == obs.hit
                    same([old.long_score, old.long_loss], [obs.score, obs.loss])
        print(f"{h}–{h + 10} h: {len(available)}/92 usable, {len(base)} unmodified hits")
    print(f"{len(paired)} common windows. Original zero and 48 h scores replicated.")


def run(raw=False, all_pixels=False):
    locked = OLD / "equal.csv"
    assert hashlib.sha256(locked.read_bytes()).hexdigest() == FILE_HASH
    kept = pd.read_csv(locked)
    controls = set(kept.loc[kept["shift"] != 0, KEY].itertuples(index=False, name=None))
    assert len(controls) == 92 and len({s for s, _ in controls}) == 16
    log = pd.read_csv(ROOT / "coverage.csv").set_index([*KEY, "hours"])
    tests = pd.read_csv(ROOT / "trials.csv.gz").set_index([*KEY, "hours", *SETTINGS]).sort_index()
    assert log.index.is_unique and set(log.index) == {(*s, h) for s in controls for h in SPANS}
    assert tests.index.is_unique and set(tests.index) == {
        (*s, *k) for s in log.index for k in MODELS
    }
    manifest = pd.read_csv(OLD / "files.csv").set_index("source_id")
    stats = pd.read_csv(ROOT / "movies.csv").set_index("source_id")
    n = 0
    for r in pd.read_csv(OLD / "ranked.csv").itertuples():
        shifts = sorted(h for s, h in controls if s == r.source_id)
        m = movie(r, shifts, manifest.loc[r.source_id], stats.loc[r.source_id], raw)
        n += replay(r, shifts, m, log, tests, all_pixels)
    summarize(controls, log, tests)
    if all_pixels:
        assert n == tests.fit.sum()
    print(f"Checked {len(tests)} trials including missing windows, independently refit {n}.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zips", action="store_true", dest="raw", help="Verify against archived ZIPs")
    cli.add_argument(
        "--all-pixels", action="store_true", help="Independently refit all usable trials"
    )
    run(**vars(cli.parse_args()))
