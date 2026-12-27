"""Align the TESS difference stamps in the sky frame, including detector rotation."""

import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parent


def geometry(metadata):
    rows = []
    for r in metadata.itertuples():
        with (
            zipfile.ZipFile(ROOT / "scratch" / f"{r.tic}_{r.sector}.zip") as z,
            fits.open(io.BytesIO(z.read(r.product))) as h,
        ):
            w = WCS(h[2].header)
            pos = w.all_pix2world([[r.x, r.y], [r.x + 1, r.y], [r.x, r.y + 1]], 0)
            offset = (pos[1:] - pos[0]) * 3600 / 21
            offset[:, 0] *= np.cos(np.radians(pos[0, 1]))
            assert np.all(abs(np.linalg.norm(offset, axis=1) - 1) < 0.15)
            rows.append(
                {
                    "tic": r.tic,
                    "sector": r.sector,
                    "e_x": offset[0, 0],
                    "n_x": offset[0, 1],
                    "e_y": offset[1, 0],
                    "n_y": offset[1, 1],
                }
            )
    pd.DataFrame(rows).to_csv(ROOT / "orientation.csv", index=False)


def stack(refresh):
    m = pd.read_csv(ROOT / "files.csv")
    if refresh:
        geometry(m)
    e = pd.read_csv(ROOT / "events.csv")
    g = (
        e[e.kind.eq("secondary")]
        .merge(m, on=["tic", "sector"])
        .merge(pd.read_csv(ROOT / "orientation.csv"), on=["tic", "sector"])
    )
    result = []
    saved = {}
    north, east = np.mgrid[-3:3.01:0.1, -3:3.01:0.1]
    with np.load(ROOT / "difference.npz", allow_pickle=False) as archive:
        for tic, part in g.groupby("tic"):
            frames = []
            others = []
            for r in part.itertuples():
                q = np.array([[r.e_x, r.e_y], [r.n_x, r.n_y]])
                image = archive[f"{tic}_{r.cycle}"]
                x, y = np.linalg.solve(q, np.stack([east, north]).reshape(2, -1)).reshape(
                    2, *east.shape
                )
                frames.append(map_coordinates(image, [r.y + y, r.x + x], order=1))
                others.append(q @ np.array([r.other_x - r.x, r.other_y - r.y]))
            pic = np.mean(frames, axis=0)
            weights = np.where(np.hypot(north, east) <= 2.4, np.maximum(pic, 0), 0)
            center = np.array([(weights * k).sum() / weights.sum() for k in (east, north)])
            delta = center - np.mean(others, axis=0)
            result.append(
                {
                    "tic": tic,
                    "n": len(part),
                    "east": center[0],
                    "north": center[1],
                    "target_distance": np.linalg.norm(center),
                    "neighbor_distance": np.linalg.norm(delta),
                    "max_individual": part.distance.max(),
                }
            )
            saved[str(tic)] = pic
    out = pd.DataFrame(result)
    out.to_csv(ROOT / "stack.csv", index=False, float_format="%.13g")
    np.savez_compressed(ROOT / "stack.npz", **saved)
    print(out.round(4).to_string(index=False))
    return out


if __name__ == "__main__":
    stack("--wcs" in sys.argv)
