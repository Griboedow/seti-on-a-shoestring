"""Recount all real and injected runs. With --zips redo the photometry independently."""

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
SPECIAL = 2253088376890879488
FIELDS = ["simple", "fitted"]


def same(a, b, tol=1.0e-7):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=True)


def raw(r, d, field):
    sys.path.insert(0, str(OLD.parent / "sky"))
    from independent import SkyCoord, archive_zip, subtract

    p = OLD / f"scratch/s{r.sector}_{r.source_id}.zip"
    tag = pd.read_csv(OLD / "files.csv").set_index("source_id").loc[r.source_id]
    assert hashlib.sha256(p.read_bytes()).hexdigest() == tag.zip_sha256
    m = archive_zip(OLD, r, SkyCoord(r.ra_now, r.dec_now, unit="deg"))
    same(m.quality, d.quality)
    same((m.time - r.tdb) * 24, d.hours)
    y, x = np.indices((21, 21))
    pos = x - m.x + 1j * (y - m.y)
    ap = abs(pos) <= 2
    kernel = np.exp(-0.5 * (abs(pos) / 0.9) ** 2)
    mag = r.phot_g_mean_mag + np.polyval([-0.00522555, 0.0891337, -0.633923, 0.0324473], r.bp_rp)
    same(r.g_loss * 10 ** (0.4 * (20.44 - mag)) * kernel[ap].sum() / kernel.sum(), d.expected)
    valid = np.isfinite(m.flux) & np.isfinite(m.err) & (m.err > 0)
    central = valid[:, abs(pos) <= 3].all(1)
    np.testing.assert_array_equal(central, d.central_valid)
    keep = central & np.isfinite(m.time) & (m.quality == 0)
    f = np.where(valid, m.flux, np.nan)
    ref = np.median(f[keep], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack(
        [np.ones((21, 21)), pos.real, pos.imag, ref - np.nanmedian(ref), gx, gy], axis=-1
    )
    ok = valid & (abs(pos) > 3) & (abs(pos) < 9.5) & np.isfinite(design).all(2)
    same(ok.sum((1, 2)), d.sky_pixels)
    simple = np.full(len(f), np.nan)
    fitted = simple.copy()
    extra = []
    zones = [ap] + [
        np.abs(pos - 7 * np.exp(theta * 1j)) <= 2
        for theta in np.linspace(0, 2 * np.pi, 8, endpoint=False)
    ]
    groups = np.r_[0, np.cumsum(np.diff(m.time) > 0.5)]
    segment = groups == groups[np.nanargmin(abs(m.time - r.tdb))]
    for j in np.flatnonzero(keep & (d.sky_pixels >= 100)):
        diff = f[j] - ref
        diff -= np.median(diff[ok[j]])
        out, _ = subtract(f[j], m.err[j], ref, design, ok[j])
        simple[j], fitted[j] = diff[ap].sum(), out[ap].sum()
        if r.source_id == SPECIAL and segment[j]:
            for i, mask in enumerate(zones):
                if np.isfinite(out[mask]).all():
                    extra.append([j, i, d.hours.iloc[j], diff[mask].sum(), out[mask].sum()])
    same(simple, d.simple, 1.0e-5)
    same(fitted, d.fitted, 1.0e-5)
    if extra:
        same(extra, field.to_numpy(), 1.0e-5)


def recount(d, row, profile=None):
    tau = d.hours.to_numpy() - 24 * row.shift
    j = np.nanargmin(abs(tau))
    use = d.simple.notna().to_numpy(copy=True)
    if row.mode == "segment":
        breaks = np.where(np.diff(tau) > 12)[0] + 1
        segment = np.searchsorted(breaks, np.arange(len(tau)), side="right")
        use &= segment == segment[j]
    assert use[j] and abs(tau[j]) < 0.25
    t = tau[use]
    flux = d[FIELDS].to_numpy()[use] / d.expected.iloc[0]
    outside = abs(t) > 72
    # A rectangle's overlap can be expressed by a clipped distance from either edge.
    if row.injected_hours:
        weights = np.clip((0.5 * row.injected_hours + 0.25 - abs(t)) / 0.5, 0, 1)
        flux -= weights[:, None]
    if outside.sum() < 200:
        assert row.state == "unavailable"
        return
    loss = np.median(flux[outside], axis=0) - flux
    ids = np.arange(-400, 401) * 2
    edges = np.r_[ids - 1, ids[-1] + 1]
    a = np.searchsorted(t, edges)
    n = np.diff(a)
    k = np.where(n >= 3)[0]
    median = np.full((len(ids), 2), np.nan)
    ranks = np.arange(n.max())
    values = loss[np.minimum(a[k, None] + ranks, len(t) - 1)]
    values[ranks[None, :] >= n[k, None]] = np.nan
    median[k] = np.nanmedian(values, axis=1)
    baseline = median[(abs(ids) > 72) & (n >= 3)]
    if len(baseline) < 30:
        assert row.state == "unavailable"
        return
    scatter = np.median(np.abs(baseline - np.median(baseline, axis=0)), axis=0) * 1.4826
    same(scatter, [row.simple_mad, row.fitted_mad])
    same(
        [outside.sum(), len(baseline), n[400], (n[388:413] < 3).sum()],
        [row.baseline_n, row.reference_bins, row.center_n, row.missing_24],
    )
    same(median[400], [row.simple_center, row.fitted_center])
    low = median.min(1) >= 0.5
    clear = (median + 2 * scatter).max(1) < 0.5
    length = 0
    start = end = np.nan
    if low[400]:
        start = ids[np.flatnonzero(~low & (ids < 0))[-1]] + 2
        end = ids[np.flatnonzero(~low & (ids > 0))[0]] - 2
        length = 1 + (end - start) // 2
    pairs = ids[:-1][clear[:-1] & clear[1:]]
    left = min(-pairs[pairs <= -4] + 1, default=np.nan)
    right = min(pairs[pairs >= 2] + 3, default=np.nan)
    same(
        [length, start, end, left, right, left + right, max(length * 2 - 4, 0)],
        [
            row.low_bins,
            row.first,
            row.last,
            row.before,
            row.after,
            row.outer_hours,
            row.inner_hours,
        ],
    )
    decision = "sustained" if length >= 26 else "bracketed" if left + right < 48 else "unresolved"
    assert row.state == decision
    if profile is not None:
        ii = np.searchsorted(ids, profile.hours)
        same(median[ii], profile[FIELDS])
        same(n[ii], profile.n)
        np.testing.assert_array_equal(low[ii], profile.low)
        np.testing.assert_array_equal(clear[ii], profile.clear)


def check_period(r, d):
    from astropy.coordinates import SkyCoord
    from scipy.interpolate import CubicSpline

    ray = SkyCoord(r.ra_now, r.dec_now, unit="deg").cartesian.xyz.value
    with np.load(ROOT.parents[1] / "footprints/trajectory.npz") as f:
        state = f["state"]
    t = r.tdb + d.hours.to_numpy() / 24
    bjd = t + CubicSpline(state[:, 0], state[:, 1:4])(t) @ ray * 499.004783836 / 86400
    positions = pd.read_csv(ROOT / "phase.csv").set_index("cycle")
    expected = set()
    for i in np.arange(-8, 9) / 2:
        t0 = r.bjd + i * 9.368
        if not bjd.min() <= t0 <= bjd.max():
            continue
        expected.add(i)
        x = positions.loc[i]
        same(t0, x.bjd)
        dt = 24 * (bjd - t0)
        ref, mid, end = [
            d[mask].dropna(subset=FIELDS)
            for mask in [(-20 <= dt) & (dt <= -10), abs(dt) <= 2, (dt >= 10) & (dt <= 20)]
        ]
        same([len(ref), len(mid), len(end)], [x.before, x.n, x.after])
        assert x.usable and min(len(ref), len(end)) >= 8 and len(mid) >= 4
        contrast = np.array(
            [
                (min(ref[h].median(), end[h].median()) - mid[h].median()) / d.expected.iloc[0]
                for h in FIELDS
            ]
        )
        same(contrast, x[FIELDS].to_numpy(dtype=float))
        assert x["pass"] == (contrast.min() >= 0.5)
    assert set(positions.index) == expected


def verify(zips=False):
    selected = OLD / "comparison.csv"
    assert (
        hashlib.sha256(selected.read_bytes()).hexdigest()
        == "8f0cc5bf6c1fe70f28058c4535c6d951c28d1a6b6d1370c3f435832137d33f63"
    )
    hits = set(pd.read_csv(selected).query("long==True").source_id)
    controls = pd.read_csv(OLD / "equal.csv").query("shift!=0")
    assert len(hits) == 11 and len(controls) == 92
    cases = {(sid, 0, 0) for sid in hits} | {
        (r.source_id, r.shift, width) for r in controls.itertuples() for width in [0, 6, 48, 60]
    }
    trials = pd.concat([pd.read_csv(ROOT / f"{name}.csv") for name in ("events", "controls")])
    assert len(trials) == 2 * len(cases)
    assert set(zip(trials.source_id, trials["shift"], trials.injected_hours, trials["mode"])) == {
        (*c, m) for c in cases for m in ["sector", "segment"]
    }
    profiles = pd.read_csv(ROOT / "profiles.csv")
    field = pd.read_csv(ROOT / "field.csv.gz")
    curves = pd.read_csv(ROOT / "curves.csv.gz")
    for r in pd.read_csv(OLD / "ranked.csv").itertuples():
        d = curves[curves.source_id == r.source_id].reset_index(drop=True)
        same(d["index"], np.arange(len(d)))
        valid = (d.quality == 0) & d.central_valid & d.hours.notna() & (d.sky_pixels >= 100)
        assert np.all(valid == d.fitted.notna()) and np.all(valid == d.simple.notna())
        if zips:
            raw(r, d, field)
        if r.source_id == SPECIAL:
            check_period(r, d)
        for row in trials[trials.source_id == r.source_id].itertuples():
            q = (
                profiles[(profiles.source_id == r.source_id) & (profiles["mode"] == row.mode)]
                if not row.shift
                else None
            )
            recount(d, row, q)
    cmp = pd.read_csv(ROOT / "comparison.csv").set_index("aperture")
    for k, g in field.groupby("aperture"):
        delta = np.median(g.loc[abs(g.hours) > 72, FIELDS], axis=0) - np.median(
            g.loc[abs(g.hours) <= 36, FIELDS], axis=0
        )
        same(delta / curves[curves.source_id == SPECIAL].expected.iloc[0], cmp.loc[k])
    print(
        f"Checked {len(curves)} frames, {len(trials)} real and control measurements, {len(cmp)} field apertures."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zips", action="store_true")
    verify(**vars(cli.parse_args()))
