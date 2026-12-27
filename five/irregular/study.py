"""Measure the held-out response of three bright rows within each K2 column."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.linalg import qr
from scipy.ndimage import maximum_filter1d

from fetch import CACHE, HERE, ROOT, inputs, verify

TARGET = "HD 139139"


def campaigns():
    first = next(inputs())[0]
    yield TARGET, "c15", first, None, None
    catalog = pd.read_csv(ROOT / "halo_control/archive.csv").set_index("pl_name")
    catalog.loc["K2-406 b", "pl_trandur"] = 4.8
    for name, run in pd.read_csv(ROOT / "halo_control/results.csv")[["name", "campaign"]].values:
        entry = catalog.loc[name]
        epic = entry.epic_hostname.split()[-1]
        other = None
        if name.startswith("HD 106315 "):
            other = catalog.loc["HD 106315 c" if name.endswith(" b") else "HD 106315 b"]
        yield name, run, f"ktwo{epic}-{run}_lpd-targ.fits.gz", entry, other


def template(t, dt, entry):
    def cover(offset, hours):
        h = hours / 48
        return np.maximum(0, np.minimum(offset + dt/2, h) - np.maximum(offset - dt/2, -h)) / dt

    if entry is None:
        boxes = pd.read_csv(ROOT / "smear/events.csv")
        assert len(boxes) == 28
        return sum(1e-6 * r.depth_ppm * cover(t - r.bkjd, r.duration_hours)
                   for r in boxes.itertuples())
    period = entry.pl_orbper
    depth = .01 * entry.pl_trandep if np.isfinite(entry.pl_trandep) else entry.pl_ratror**2
    phase = (t - (entry.pl_tranmid - 2454833) + period/2) % period - period/2
    return depth * cover(phase, entry.pl_trandur)


def projection(design):
    q, r, _ = qr(design, mode="economic", pivoting=True)
    return q[:, abs(r.diagonal()) > abs(r.diagonal()).max() * 1e-11]


def nuisance(t, x, y):
    knots = np.r_[[t.min()]*4, np.arange(t.min()+1, t.max(), 1), [t.max()]*4]
    basis = BSpline.design_matrix(t, knots, 3).toarray()
    terms = [x**k * y**(j-k) for j in (1, 2, 3) for k in range(j+1)]
    return np.column_stack([basis, *terms, (t - t.mean()) * x, (t - t.mean()) * y])


def scale(x):
    return 1.4826 * np.median(abs(x-np.median(x)))


def load(path, entry, other):
    with fits.open(path) as hd:
        data, hdr = hd[1].data, hd[1].header
        dt = hdr["TIMEDEL"]
        flux = np.nan_to_num(data["FLUX"].astype(float))
        raw = np.maximum(0, data["RAW_CNTS"].astype(float))
        t, x, y = [data[k].astype(float) for k in ("TIME", "POS_CORR1", "POS_CORR2")]
        assert np.all(np.diff(data["CADENCENO"]) == 1)
        good = (data["QUALITY"] == 0) & np.isfinite(t+x+y) & (flux.sum((1, 2)) > 0)

    # Fill missing timestamps for the cyclic template only, never the light curve.
    idx = np.arange(len(t))
    valid = np.isfinite(t)
    t = np.interp(idx, idx[valid], t[valid] - dt*idx[valid]) + dt*idx
    h = template(t, dt, entry)
    if other is not None:
        good &= template(t, dt, other) == 0
    design = nuisance(t, x/.1, y/.1)
    q = projection(design[good])
    z = flux[good].sum((1, 2))
    r = z - q @ (q.T @ z)
    good[good] = abs(r - np.median(r)) <= 30 * scale(r)
    training = good & (maximum_filter1d(h, size=5, mode="constant") == 0)
    col = int(np.median(flux[training].sum(axis=1), axis=0).argmax())
    p05 = np.percentile(flux[training, :, col], 5, axis=0)
    med = np.median(flux[training, :, col], axis=0)
    floors = np.lib.stride_tricks.sliding_window_view(p05, 3).min(axis=1)
    row = int(floors.argmax())
    region = slice(row, row+3)
    info = dict(n=int(good.sum()), overlap=int((h[good] > 0).sum()),
                col=col+hdr["1CRV5P"], first_row=row+hdr["2CRV5P"],
                peak_e_s=med.max(), flatness=floors[row]/med.max())
    assert np.all(flux[good, :, col].sum(axis=1) > 0)
    series = []
    for pixels, key in [(flux, "share"), (raw, "raw_share")]:
        total = pixels.sum((1, 2))
        column = pixels[:, :, col].sum(axis=1)
        p = pixels[:, region, col].sum(axis=1)
        f = np.median(p[training] / column[training])
        info[key] = f
        baseline = np.median(total[good])
        series.extend([-total[good]/baseline, -p[good]/(baseline*f)])
        if key == "share":
            instant = p[good] / column[good] / f
            # Keep all rows for a descriptive breakdown of the preselected contrast.
            by_row = -pixels[good, :, col] / baseline
            profile = pd.DataFrame(dict(row=hdr["2CRV5P"]+np.arange(len(p05)), p05=p05, median=med,
                                         core=np.isin(np.arange(len(p05)), np.arange(row,row+3))))
    return (h, np.flatnonzero(good), design[good], np.column_stack([*series, by_row]),
            instant, profile, info)


def direct_fit(x, g, y):
    """Ordinary least squares on a single placement, with nuisance terms."""
    q = projection(x)
    w = g - q @ (q.T @ g)
    return (w @ (y - y.mean(axis=0))) / (w @ w)


def shifted(x, ii, h, y):
    q = projection(x)
    resid = y - q @ (q.T @ y)

    def corr(values, pattern):
        buf = np.zeros((len(h), values.shape[1]))
        buf[ii] = values
        ft = np.fft.rfft(buf, axis=0) * np.fft.rfft(pattern).conj()[:, None]
        return np.fft.irfft(ft, n=len(h), axis=0)

    power = corr(np.ones((len(ii), 1)), h*h)[:, 0]
    norm = np.sqrt(np.maximum(0, power - (corr(q, h)**2).sum(axis=1)))
    ok = np.flatnonzero((power >= .5 * power[0]) & (norm > 1e-10))
    assert len(ok) >= 257 and ok[0] == 0
    scores = corr(resid, h)[ok] / norm[ok, None]
    coeff = scores[0] / norm[0]
    np.testing.assert_allclose(coeff, direct_fit(x, h[ii], y), atol=1e-7)
    return q, scores, coeff, ok, norm[ok]


def analyze(path, entry, other):
    h, ii, x, y, ratio, profile, out = load(path, entry, other)
    q, scores, fits0, ok, norm = shifted(x, ii, h, y)
    a, b, raw_a, raw_b = fits0[:4]
    profile["depth_in_total_units"] = fits0[4:]
    diff = scores[:, 0] - scores[:, 1]
    direct = scores[:, 0]
    da_rank = (direct >= direct[0]).mean()
    diff_rank = (diff >= diff[0]).mean()
    halves = []
    for mask in [ii < len(h)//2, ii >= len(h)//2]:
        if not (h[ii[mask]] > 0).any():
            halves.append(np.nan)
            continue
        u, v = direct_fit(x[mask], h[ii[mask]], y[mask, :2])
        halves.append(u-v)
    pooled = a > 0 and b < .5*a and da_rank <= .01 and diff_rank <= .01
    out.update(A=a, B=b, B_over_A=b/a, contrast=a-b, raw_A=raw_a, raw_B=raw_b, raw_difference=raw_a-raw_b,
               early=halves[0], late=halves[1], shifts=len(ok), rank_A=da_rank, rank_difference=diff_rank,
               scatter_A=scale(direct)/norm[0], scatter_difference=scale(diff)/norm[0], pooled=pooled,
               both_halves=all(d>0 for d in halves), full=pooled and raw_a>raw_b and all(d>0 for d in halves))
    # Add a loss in full-image units, redistributing it within the column.
    # Projection is linear because the original cadence mask is frozen.
    chosen = np.linspace(1, len(ok)-1, 256).astype(int)
    g = h[(ii[:, None] - ok[chosen]) % len(h)]
    w = g - q @ (q.T @ g)
    np.testing.assert_allclose(np.linalg.norm(w, axis=0), norm[chosen], atol=1e-12)
    sa = direct[chosen] + a*norm[chosen]
    sb = scores[chosen, 1]
    injected_b = a*(w*(g*ratio[:, None])).sum(axis=0)/norm[chosen]
    sims = pd.DataFrame(dict(shift=ok[chosen], A=sa/norm[chosen]))
    for key, test_b in [("uniform", sb+injected_b), ("outside", sb)]:
        def ranks(ref, trial):
            return 1 - np.searchsorted(np.sort(ref), trial, side="left")/len(ref)
        hits = (sa > 0) & (test_b < .5*sa) & (ranks(direct, sa) <= .01) & (ranks(diff, sa-test_b) <= .01)
        out[key+"_hits"] = int(hits.sum())
        sims[key+"_B"] = test_b/norm[chosen]
        sims[key+"_flag"] = hits
    out["sensitive"] = out["uniform_hits"] <= .05*256 and out["outside_hits"] >= .80*256
    out["eligible"] = out["sensitive"] and out["flatness"] >= .8 and out["overlap"] >= 12 and da_rank <= .01
    return out, profile, sims


def main():
    hashes = {name: digest for name, digest, url in inputs()}
    results = []
    profiles, tests = [], []
    for name, run, filename, entry, other in campaigns():
        path = CACHE / filename
        if not path.exists():
            if name == TARGET:
                raise FileNotFoundError("Run fetch.py first")
            print("Unavailable", name, run)
            continue
        verify(path, hashes[filename])
        record, profile, sim = analyze(path, entry, other)
        tag = dict(name=name, campaign=run)
        results.append(dict(**tag, **record))
        profiles.append(profile.assign(**tag))
        tests.append(sim.assign(**tag))
    summary = pd.DataFrame(results)
    for filename, tab in [("summary", summary), ("rows", pd.concat(profiles)), ("trials", pd.concat(tests))]:
        tab.to_csv(HERE / (filename+".csv"), index=False, float_format="%.10g")
    print(summary[["name", "campaign", "n", "flatness", "A", "B", "raw_difference", "early", "late",
                   "rank_A", "rank_difference", "uniform_hits", "outside_hits", "full", "eligible"]].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
