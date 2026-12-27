"""Measure both T16 labels on common images, using only the locked windows."""

import hashlib
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parent
SKY = ROOT.parent / "sky"
TIC = 150322222
A, B, C = 5481831003731432704, 5481831003731433088, 5481831038091171328
CLOCKS = ["locked", "T16 even", "T16 odd"]
HEIGHT = 13
Y, X = np.indices((HEIGHT, HEIGHT))


def gaia():
    ranked = pd.read_csv(SKY / "ranked.csv")
    anchor = ranked.loc[ranked.source_id == A].iloc[0]
    # Get the exact integer clock directly from the int64 column.
    transit = int(ranked.loc[ranked.source_id == A, "transit_id"].iloc[0])
    visits = pd.read_csv(SKY / "visits.csv.gz")
    refs = pd.read_csv(SKY / "references.csv.gz")
    rows = []
    for sid, label, table in [(A, "A", visits), (B, "B", refs), (C, "C", refs)]:
        g = table[(table.source_id == sid) & (table.g_n_obs >= 7) & (table.g_flux > 0)]
        ids = g.transit_id.to_numpy(dtype=np.int64)
        same = ((ids >> 12) & 31) == ((transit >> 12) & 31)
        seconds = ((ids >> 17) - (transit >> 17)) * 0.0002048
        j = np.flatnonzero(same & (abs(seconds) <= 2))
        info = {"source_id": sid, "label": label, "observed": bool(len(j))}
        if len(j):
            k = j[np.argmin(abs(seconds[j]))]
            f = g.g_flux.to_numpy()
            other = np.delete(f, k)
            med = np.median(other)
            info.update(
                transit_id=str(ids[k]),
                seconds=seconds[k],
                n_other=len(other),
                baseline=med,
                rate=f[k],
                loss=1 - f[k] / med,
                scatter=1.4826 * np.median(abs(other - med)) / med,
                bjd=anchor.bjd,
            )
        rows.append(info)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "host_gaia.csv", index=False, float_format="%.14g")
    return out


def extract():
    positions = pd.read_csv(SKY / "nearby.csv").query("target==@A").set_index("source_id")
    sky = positions.loc[[A, B], ["ra", "dec"]].to_numpy()
    refs, centers, coords, index = [], [], [], []
    windows = pd.read_csv(ROOT / "alias_windows.csv")
    for split in ["train", "test"]:
        files = pd.read_csv(ROOT / f"{split}_files.csv")
        raw = pd.read_csv(ROOT / f"{split}.csv.gz")
        raw = raw[raw.tic == TIC].sort_values("bjd").reset_index(drop=True)
        cubes = {}
        for m in files[files.tic == TIC].itertuples(index=False):
            name = ROOT / "scratch" / f"{TIC}_{m.sector}.zip"
            with zipfile.ZipFile(name) as archive:
                data = archive.read(m.product)
            assert hashlib.sha256(data).hexdigest() == m.sha256
            with fits.open(io.BytesIO(data), memmap=False) as h:
                pos = WCS(h[2].header).all_world2pix(sky, 0)
                assert np.hypot(*(pos[0] - [m.x, m.y])) < 0.01
                rows = raw[raw.sector == m.sector]
                frame = h[1].data
                idx = rows["index"].to_numpy()
                assert np.all(frame["QUALITY"][idx] == 0)
                cubes[m.sector] = (pos, rows.bjd.to_numpy(), frame["FLUX"][idx].astype("f4"))
        sample = windows[(windows.split == split) & windows.clock.isin(CLOCKS) & ~windows.widened]
        for r in sample.itertuples(index=False):
            j = np.argmin(abs(raw.bjd.to_numpy() - r.btjd))
            sector = int(raw.sector.iloc[j])
            pos, t, frames = cubes[sector]
            dt = (t - r.btjd) * 24
            take = abs(dt) <= r.hours / 2
            before, after = [(s * dt >= 6) & (s * dt <= 18) for s in (-1, 1)]
            ok = take.sum() >= 2 and min(before.sum(), after.sum()) >= 4
            row = {
                "split": split,
                "sector": sector if take.any() else None,
                "clock": r.clock,
                "cycle": r.cycle,
                "btjd": r.btjd,
                "hours": r.hours,
                "n": take.sum(),
                "before": before.sum(),
                "after": after.sum(),
                "ok": ok,
                "stamp": -1,
            }
            if ok:
                left, right = [
                    np.nanmedian(frames[k].astype(float), axis=0) for k in (before, after)
                ]
                ref = (left + right) / 2
                center = np.mean(frames[take].astype(float), axis=0)
                row["stamp"] = len(refs)
                refs.append(ref)
                centers.append(center)
                coords.append(pos)
            index.append(row)
    np.savez_compressed(ROOT / "host_stamps.npz", reference=refs, center=centers, xy=coords)
    pd.DataFrame(index).to_csv(ROOT / "host_windows.csv", index=False, float_format="%.13g")


def fit_image(ref, center, xy, model, width):
    x, y = X - xy[:, 0].mean(), Y - xy[:, 1].mean()
    radius = np.hypot(x, y)
    design = [np.ones_like(x), x, y]
    if model == "gradient":
        design += [ref - np.nanmedian(ref), *np.gradient(ref)]
    work = np.stack(design, axis=2)
    diff = ref - center
    finite = np.isfinite(work).all(axis=2) & np.isfinite(diff)
    bg = (radius > 3) & (radius <= 5.8) & finite
    core = (radius <= 3) & finite
    assert bg.sum() >= 40 and core.sum() >= 24
    fit = np.linalg.lstsq(work[bg], diff[bg], rcond=None)[0]
    residual = diff - work @ fit

    def gaussian(sigma):
        p = np.stack(
            [np.exp(-0.5 * ((X - u) ** 2 + (Y - v) ** 2) / sigma**2) for u, v in xy], axis=-1
        )
        return p / p.sum(axis=(0, 1))

    # Signed amplitudes. Calibrate the response to pure A and B sources
    # injected at width 0.8, allowing the fitted profile to be mismatched.
    inverse = np.linalg.pinv(gaussian(width)[core])
    a, b = inverse @ residual[core]
    mock = gaussian(0.8)
    nuisance = np.linalg.lstsq(work[bg], mock[bg], rcond=None)[0]
    cal = inverse @ (mock - work @ nuisance)[core]
    b_fraction = cal[1] / cal.sum(axis=0)
    dx, dy = xy[1] - xy[0]
    projection = ((X - xy[0, 0]) * dx + (Y - xy[0, 1]) * dy) / (dx**2 + dy**2)
    return {
        "a": a,
        "b": b,
        "total": a + b,
        "centroid_sum": np.sum(residual[core] * projection[core]),
        "pixel_sum": np.sum(residual[core]),
        "mock_a": b_fraction[0],
        "mock_b": b_fraction[1],
        "pair_pix": np.hypot(dx, dy),
    }


def summary(table):
    rng = np.random.default_rng(20261227)
    sectors = np.sort(table.sector.unique())
    draw = rng.integers(len(sectors), size=(5000, len(sectors)))
    rows = []
    for (time, model, width), q in table.groupby(["hours", "model", "width"]):
        info = {"hours": time, "model": model, "width": width}
        dist = {}
        for key in CLOCKS:
            z = q[q.clock == key]
            sums = z.groupby("sector")[["a", "b"]].sum().reindex(sectors, fill_value=0.0).to_numpy()
            boot = sums[draw].sum(axis=1)
            rate = boot.sum(axis=1)
            good = rate > 0
            # Keep sign reversals in resampled fits. Conditioning the ratio
            # on a positive sum can conceal a denominator consistent with zero.
            fr = np.divide(boot[:, 1], rate, out=np.full(len(rate), np.nan), where=rate != 0)
            total_lo, total_hi = np.quantile(rate, [0.025, 0.975])
            contrast_lo, contrast_hi = np.quantile(boot[:, 0] - boot[:, 1], [0.025, 0.975])
            without = sums.sum(axis=0) - sums
            deleted = without[:, 1] / without.sum(axis=1)
            dist[key] = fr
            low, high = np.nanquantile(fr, [0.025, 0.975]) if good.any() else (np.nan, np.nan)
            row = dict(
                **info,
                clock=key,
                events=len(z),
                sectors=z.sector.nunique(),
                mean_a=z.a.mean(),
                mean_b=z.b.mean(),
                total=z.total.mean(),
                b_fraction=z.b.sum() / z.total.sum() if z.total.sum() > 0 else np.nan,
                lo=low,
                hi=high,
                positive=good.mean(),
                total_lo=total_lo,
                total_hi=total_hi,
                contrast_lo=contrast_lo,
                contrast_hi=contrast_hi,
                drop_one_min=np.min(deleted),
                drop_one_max=np.max(deleted),
                projected=z.centroid_sum.sum() / z.pixel_sum.sum()
                if z.pixel_sum.sum() > 0
                else np.nan,
                mock_a=z.mock_a.mean(),
                mock_b=z.mock_b.mean(),
            )
            rows.append(row)
        delta = dist["T16 even"] - dist["locked"]
        matched = rows[-2]
        locked = rows[-3]
        matched.update(
            delta=matched["b_fraction"] - locked["b_fraction"],
            delta_lo=np.nanquantile(delta, 0.025),
            delta_hi=np.nanquantile(delta, 0.975),
        )
    return pd.DataFrame(rows)


def run():
    a = gaia()
    if "--extract" in sys.argv:
        extract()
    windows = pd.read_csv(ROOT / "host_windows.csv")
    detail = []
    with np.load(ROOT / "host_stamps.npz") as data:
        refs, mid, xy = (data[k] for k in ("reference", "center", "xy"))
        assert len(refs) == windows.ok.sum()
        for r in windows[windows.ok].itertuples(index=False):
            j = r.stamp
            for model in ("plane", "gradient"):
                for width in (0.65, 0.8, 1.05):
                    fit = fit_image(refs[j], mid[j], xy[j], model, width)
                    detail.append(dict(**r._asdict(), model=model, width=width, **fit))
    d = pd.DataFrame(detail)
    results = summary(d)
    d[d.width == 0.8].to_csv(ROOT / "host_fits.csv", index=False, float_format="%.12g")
    results.to_csv(ROOT / "host_summary.csv", index=False, float_format="%.12g")
    print(a[["label", "seconds", "n_other", "loss", "scatter"]].round(5).to_string(index=False))
    cols = [
        "hours",
        "model",
        "clock",
        "events",
        "total",
        "b_fraction",
        "lo",
        "hi",
        "positive",
        "projected",
        "delta",
        "delta_lo",
        "delta_hi",
    ]
    print(results[results.width == 0.8][cols].round(3).to_string(index=False))


if __name__ == "__main__":
    run()
