"""Display the native, core-masked images in the only repeat scan and shared trends."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle

from extract import BAD_BITS
from prepare import ROOT, SCRATCH


def main():
    q = pd.read_csv(ROOT / "repeat.csv").query("method=='primary'")
    t = q[(q.role == "target") & (q.band == 1)].iloc[0]
    ink = "#183349"
    gray = "#455F70"
    plt.rcParams.update(
        {
            "font.size": 10.2,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.edgecolor": "#BECDD2",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "xtick.color": gray,
            "ytick.color": gray,
            "figure.facecolor": "white",
        }
    )
    fig, ax = plt.subplots(
        1, 3, figsize=(11.8, 4.4), gridspec_kw={"width_ratios": [1.0, 1.0, 1.62]}
    )
    fig.subplots_adjust(left=0.042, right=0.978, bottom=0.224, top=0.749, wspace=0.265)
    fig.text(
        0.043,
        0.914,
        "One star, opposite detector edges, 11 seconds apart",
        weight="bold",
        fontsize=16,
    )
    fig.text(
        0.043,
        0.832,
        "The predicted orbital change in W1 is less than 0.004%. Most stars in the overlap also appear fainter in frame 186.",
        color=gray,
        fontsize=10.4,
    )
    for i, frame in enumerate((185, 186)):
        stem = SCRATCH / f"02773a{frame}-w1"
        a = fits.getdata(str(stem) + "-int-1b.fits", memmap=False)
        m = fits.getdata(str(stem) + "-msk-1b.fits.gz", memmap=False)
        x, y = t[f"x_{frame}"], t[f"y_{frame}"]
        ix, iy = np.meshgrid(round(x) + np.arange(-8, 9), round(y) + np.arange(-8, 9))
        r = np.hypot(ix - x, iy - y)
        z = a[iy, ix].astype(float)
        z[(r < 2.0) | (r > 7.5) | ((m[iy, ix].astype(np.int64) & BAD_BITS) != 0)] = (
            np.nan
        )
        cm = plt.get_cmap("magma").copy()
        cm.set_bad("#EDF2F4")
        ax[i].imshow(
            z,
            origin="lower",
            interpolation="nearest",
            cmap=cm,
            norm=AsinhNorm(linear_width=30, vmin=0, vmax=3000),
        )
        for radius in (2.0, 7.5):
            ax[i].add_patch(
                Circle(
                    (8 + x - round(x), 8 + y - round(y)),
                    radius,
                    fill=False,
                    color="#72CFD1",
                    lw=1.1,
                )
            )
        ax[i].set_title(
            f"W1    /    frame {frame}    ·    y = {y:.0f}",
            loc="center",
            weight="bold",
            fontsize=10.1,
            pad=8,
        )
        ax[i].axis("off")
    a = ax[2]
    a.axhline(0, color="#98A8AF", lw=1)
    for band, c in [(1, "#10658B"), (2, "#AF5513")]:
        v = q[q.band == band]
        for role, marker, size in [
            ("cal", "o", 28),
            ("test", "s", 49),
            ("target", "D", 74),
        ]:
            p = v[v.role == role]
            a.scatter(
                p.mag,
                100 * p.change,
                marker=marker,
                color=c,
                s=size,
                edgecolor="white",
                lw=0.6,
                zorder=4,
                label=f"W{band}" if role == "cal" else None,
            )
    a.set_xlim(7.45, 11.8)
    a.set_ylim(-28, 11)
    a.grid(axis="y", color="#D2E0E5", lw=0.6)
    a.set_xticks(np.arange(8, 12))
    a.set_xlabel("Catalog magnitude in each band")
    a.set_title(
        "Flux change relative to pair mean (%)", fontsize=10.3, weight="bold", pad=8
    )
    a.legend(
        frameon=False,
        loc="lower left",
        ncols=2,
        fontsize=9.4,
        handletextpad=0.1,
        columnspacing=0.8,
    )
    fig.text(
        0.043,
        0.062,
        "The W1 images show retained pixels on a shared intensity scale. Diamonds mark LHS 1817, squares the held-out star, dots the calibrators.",
        fontsize=9.3,
        color=gray,
    )
    fig.savefig(ROOT / "repeat.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
