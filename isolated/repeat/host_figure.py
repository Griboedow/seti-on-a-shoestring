"""Visualize measured 3-hour difference images rotated into a common orientation."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parent


def align(ref, obs, coords):
    y, x = np.indices(obs.shape)
    u, v = coords.mean(axis=0)
    radius = np.hypot(x - u, y - v)
    basis = np.stack(
        [np.ones_like(x), x - u, y - v, ref - np.nanmedian(ref), *np.gradient(ref)], axis=-1
    )
    keep = (radius > 3) & (radius <= 5.8) & np.isfinite(basis).all(axis=2) & np.isfinite(obs)
    image = ref - obs
    fit = np.linalg.lstsq(basis[keep], image[keep], rcond=None)[0]
    residual = image - basis @ fit
    # Positive x runs from A to B. The vertical direction is the perpendicular.
    right, up = coords[1] - coords[0]
    yy, xx = np.mgrid[-2.2:2.2:89j, -2.2:2.2:89j]
    unit = np.hypot(right, up)
    grid_x = u + (right * xx - up * yy) / unit
    grid_y = v + (up * xx + right * yy) / unit
    return map_coordinates(residual, [grid_y, grid_x], order=1)


def main():
    rows = pd.read_csv(ROOT / "host_windows.csv")
    with np.load(ROOT / "host_stamps.npz") as data:
        refs, mid, xy = (data[k] for k in ("reference", "center", "xy"))
    groups = []
    for key in ("locked", "T16 even", "T16 odd"):
        ids = rows[(rows.clock == key) & rows.ok & (rows.hours == 3)].stamp.to_numpy()
        stack = np.stack([align(refs[k], mid[k], xy[k]) for k in ids])
        groups.append((np.median(stack, axis=0), len(ids)))
    ink = "#162F42"
    plt.rcParams.update({"text.color": ink, "font.family": "DejaVu Sans", "font.size": 10})
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 4.35))
    fig.subplots_adjust(left=0.04, right=0.96, wspace=0.18, bottom=0.18, top=0.81)
    titles = ["Stronger sequence", "T16 even cycles", "T16 odd cycles"]
    limit = np.ceil(max(np.max(abs(a)) for a, _ in groups[1:]) * 2) / 2
    for i, (ax, (image, n)) in enumerate(zip(axes, groups)):
        span = np.ceil(np.max(abs(image))) if not i else limit
        im = ax.imshow(
            image,
            origin="lower",
            extent=(-2.225, 2.225, -2.225, 2.225),
            vmin=-span,
            vmax=span,
            cmap="RdBu_r",
            interpolation="nearest",
        )
        for side, letter in [(-1, "A"), (1, "B")]:
            px = side * 0.5 * np.median(np.linalg.norm(xy[:, 1] - xy[:, 0], axis=1))
            ax.text(px, 1.88, letter, ha="center", va="center", fontweight="bold", color=ink)
            ax.plot([px, px], [1.64, 0.18], ls=":", color=ink, lw=1)
            ax.scatter(
                [px], [0], s=46, marker="o", facecolors="none", edgecolors="white", linewidth=2.8
            )
            ax.scatter(
                [px], [0], s=46, marker="o", facecolors="none", edgecolors=ink, linewidth=1.1
            )
        ax.set_title(titles[i], weight="bold", pad=10, fontsize=12)
        ax.set_xticks([])
        ax.set_yticks([])
        for edge in ax.spines.values():
            edge.set_visible(False)
        ax.plot([-1.9, -0.9], [-1.85, -1.85], color=ink, lw=2)
        ax.text(-1.4, -1.71, "1 pixel", ha="center", color=ink, fontsize=8)
        ax.text(1.95, -1.92, f"{n} windows", ha="right", color=ink, fontsize=8.5)
        bar = fig.colorbar(
            im,
            ax=ax,
            orientation="horizontal",
            pad=0.06,
            fraction=0.06,
            aspect=24,
            ticks=[-span, 0, span],
        )
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=0, colors=ink, pad=3)
    fig.text(
        0.5,
        0.038,
        "Median difference (electrons/s per pixel)    •    Red shows loss    •    The left scale is wider",
        ha="center",
        fontsize=10,
        color=ink,
    )
    fig.savefig(ROOT / "host.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
