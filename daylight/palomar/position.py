"""Difference-image check for the individual simultaneous measurements."""

import numpy as np
import pandas as pd
from acquire import ROOT, SCR
from search import write
from space import extract


def main():
    v = pd.read_csv(ROOT / "visits.csv")
    v = v[v.ap == 0]
    with np.load(SCR / "m7.npz") as data:
        x, y = float(data["x"]), float(data["y"])
        t, q, f, e = (data[k] for k in ["time", "quality", "flux", "error"])
    _, _, sky, _ = extract(f, e, x, y)
    yy, xx = np.indices(f.shape[1:])
    stats = []
    stamps = []
    for group in ["first", "second", "both"]:
        selected = v if group == "both" else v[(v.visit <= 2) == (group == "first")]
        delta = t[:, None] - selected.btjd.values
        images = []
        counts = []
        for shift in (-0.25, 0, 0.25):
            ok = (
                (q == 0)
                & np.isfinite(sky)
                & (abs(delta - shift) <= 15 / 1440).any(axis=1)
            )
            assert ok.sum() >= 5
            images.append(np.nanmedian(f[ok] - sky[ok, None, None], axis=0))
            counts.append(ok.sum())
        diff = 0.5 * (images[0] + images[2]) - images[1]
        peak = np.nanmax(diff)
        weight = np.where(diff >= 0.5 * peak, diff, 0).clip(0)
        dx = np.average(xx, weights=weight) - x
        dy = np.average(yy, weights=weight) - y
        py, px = np.unravel_index(np.nanargmax(diff), diff.shape)
        stats.append(
            {
                "group": group,
                "x": x,
                "y": y,
                "before": counts[0],
                "core": counts[1],
                "after": counts[2],
                "peak": peak,
                "peak_offset": np.hypot(px - x, py - y),
                "dx": dx,
                "dy": dy,
                "centroid_offset": np.hypot(dx, dy),
            }
        )
        stamps.append(np.stack(images))
    table = pd.DataFrame(stats)
    write(table, "position")
    np.savez_compressed(ROOT / "position.npz", stamps=np.array(stamps))
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
