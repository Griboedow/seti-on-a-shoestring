"""Localize stacked losses with two sky models and resolved Gaia comparisons."""

import io
import sys
import zipfile

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from field import differences
from hours import JAN, KEYS, ROOT, subset
from measure import X, Y, residual


def neighbor(name):
    t = pd.read_csv(ROOT / "tic.csv", dtype={"gaia": str})
    return t[t.target == name].sort_values("arcsec").iloc[1]


def position(w, r, n):
    file = w / "scratch" / f"s{r.sector}_{r.source_id}.zip"
    with zipfile.ZipFile(file) as z:
        for name in z.namelist():
            if not name.lower().endswith(".fits"):
                continue
            with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
                if h[0].header["CAMERA"] == r.camera and h[0].header["CCD"] == r.ccd:
                    return WCS(h[2].header).all_world2pix([[n.ra, n.dec]], 0)[0]
    raise ValueError(name)


def centroid(diff, x, y):
    mask = np.hypot(X - x, Y - y) <= 2.4
    weight = np.where(mask, np.maximum(diff, 0.0), 0)
    return np.array([(weight * X).sum(), (weight * Y).sum()]) / weight.sum()


def localize(m, r, pos, full):
    xy = np.array([m["x"], m["y"]])
    x, y = X - xy[0], Y - xy[1]
    radius = np.hypot(x, y)
    dt = (m["t"] - r.tdb) * 24
    f = m["flux"].astype(float)
    e = m["err"].astype(float)
    valid = np.isfinite(f + e) & (e > 0)
    f[~valid] = np.nan
    ok = (m["quality"] == 0) & valid[:, radius <= 3].all(axis=1)
    near = np.flatnonzero(ok & (abs(dt) <= 2))
    near = near[np.argsort(abs(dt[near]))[:6]]
    far = np.flatnonzero(ok & (abs(dt) >= 10) & (abs(dt) <= 20))
    assert len(near) == 6 and len(far) >= 16
    ref = np.median(f[far], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack([np.ones_like(x), x, y, ref - np.nanmedian(ref), gx, gy], axis=-1)
    bg = np.isfinite(design).all(axis=2) & (radius > 3) & (radius < 9.5)
    if not full:
        design = design[:, :, :3]

    def stack(p, loc=None):
        k = 0
        if loc is not None:
            k = np.exp(-0.5 * ((X - loc[0]) ** 2 + (Y - loc[1]) ** 2) / 0.81)
            k *= r.rate / k.sum()
        return np.median(
            [residual(f[j] - k, e[j], ref, design, bg & valid[j])[0] for j in p], axis=0
        )

    base = stack(far)
    loss = base - stack(near)
    out = {}
    for key, image in [
        ("observed", loss),
        ("injected_target", base - stack(far, xy)),
        ("injected_neighbor", base - stack(far, pos)),
    ]:
        center = centroid(image, *xy)
        out[key + "_x"], out[key + "_y"] = center
        out[key + "_target_distance"] = np.linalg.norm(center - xy)
        out[key + "_neighbor_distance"] = np.linalg.norm(center - pos)
    return out, loss


def run(update):
    measurements = []
    pictures = {}
    geometry = []
    if not update:
        stored = pd.read_csv(ROOT / "positions.csv").set_index("source_id")
    with np.load(ROOT / "hours.npz") as data:
        for i, r in enumerate(subset().itertuples()):
            if i == 0:
                continue
            w = JAN if r.sector == 20 else ROOT
            n = neighbor(r.source_id)
            m = {k: data[f"{i}_{k}"] for k in KEYS}
            ref = pd.read_csv(w / "references.csv.gz")
            g = ref[(ref.target == r.source_id) & (ref.source_id == int(n.gaia))]
            dt = differences(g.transit_id, r.transit_id)
            j = np.argmin(abs(dt))
            assert abs(dt[j]) <= 2
            base = np.median(np.delete(g.g_flux.to_numpy(), j))
            loss = 1 - g.g_flux.iloc[j] / base
            if update:
                pos = np.array(position(w, r, n))
            else:
                pos = stored.loc[r.source_id, ["x", "y"]].to_numpy(dtype=float)
            geometry.append({"source_id": r.source_id, "tic": n.tic, "x": pos[0], "y": pos[1]})
            for model in ["full", "sky"]:
                out, image = localize(m, r, pos, model == "full")
                pictures[f"{r.source_id}_{model}"] = image
                measurements.append(
                    dict(
                        source_id=r.source_id,
                        model=model,
                        neighbor_tic=n.tic,
                        neighbor_gaia=int(n.gaia),
                        neighbor_sec=dt[j],
                        neighbor_n=len(g) - 1,
                        neighbor_loss=loss,
                        max_rate=10 ** (0.4 * (20.44 - n.Tmag)),
                        target_x=float(m["x"]),
                        target_y=float(m["y"]),
                        **out,
                    )
                )
    if update:
        pd.DataFrame(geometry).to_csv(ROOT / "positions.csv", index=False)
    d = pd.DataFrame(measurements)
    d.to_csv(ROOT / "blends.csv", index=False, float_format="%.14g")
    np.savez_compressed(ROOT / "difference.npz", **pictures)
    print(
        d[
            [
                "source_id",
                "model",
                "neighbor_loss",
                "max_rate",
                "observed_target_distance",
                "observed_neighbor_distance",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run("--wcs" in sys.argv)
