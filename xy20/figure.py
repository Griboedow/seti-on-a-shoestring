"""Render real detector crops and held-out prediction errors."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits

from plates import ROOT, fetch, stamp

DARK = "#152c40"
STEEL = "#486175"
TEAL = "#007788"
OCHRE = "#b6541f"


def run():
    images = pd.read_csv(ROOT / "images.csv", dtype={"station": str})
    plates = pd.read_csv(ROOT / "measurements.csv").merge(
        images, on=["jd", "filename"], validate="one_to_one"
    )
    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "axes.labelcolor": STEEL,
            "text.color": DARK,
            "xtick.color": STEEL,
            "ytick.color": DARK,
        }
    )
    fig = plt.figure(figsize=(12, 7.65), facecolor="white")
    fig.text(
        0.055, 0.939, "Four archival exposures of 2013 XY20", fontsize=20, weight="bold"
    )
    fig.text(
        0.055,
        0.898,
        "Mayall 4 m  /  Kitt Peak  /  3 January 2014 UTC  /  30 s each  /  detector axes, centred on the fitted source",
        fontsize=11,
        color=STEEL,
    )
    for i, r in enumerate(plates.itertuples()):
        with fits.open(fetch(r)) as h:
            im = stamp(h[r.ext].data, r.x, r.y, 20)
        ax = fig.add_axes([0.055 + 0.23 * i, 0.570, 0.196, 0.298])
        ax.imshow(
            (im - r.bg) / r.noise,
            origin="lower",
            vmin=-2.2,
            vmax=11,
            cmap="gray",
            interpolation="nearest",
        )
        ax.plot([3, 3 + 2 / 0.261], [3, 3], color="white", lw=2)
        ax.text(3, 4.8, "2″", color="white", fontsize=10)
        ax.axis("off")
        ax.text(
            0.5,
            -0.105,
            r.utc[11:19] + ("   •   raw" if i == 3 else "   •   reduced"),
            transform=ax.transAxes,
            ha="center",
            fontsize=10,
        )
    fitted = pd.read_csv(ROOT / "fits.csv")
    held = pd.read_csv(ROOT / "held_out.csv")
    ref = fitted.loc[fitted.balanced & fitted.train.eq("other")].set_index("model")
    held = held.loc[held.coverage.eq("other") & held.by.eq("night")]
    labels = [
        "Gravity only",
        "Normal only",
        "Constant RTN",
        "Normal drift",
        "Orbital phase",
    ]
    names = ["gravity", "normal", "steady", "drift", "phase"]
    left = fig.add_axes([0.17, 0.117, 0.305, 0.286])
    right = fig.add_axes([0.575, 0.117, 0.352, 0.286])
    fig.text(0.055, 0.468, "A   Held-out position errors", weight="bold", fontsize=13.5)
    fig.text(0.55, 0.468, "B   Other site-date groups", weight="bold", fontsize=13.5)
    fig.text(
        0.055,
        0.431,
        "Fitted to 77 catalogue positions from 24 groups",
        fontsize=10,
        color=STEEL,
    )
    fig.text(
        0.55,
        0.431,
        "One group left out at a time. Diamonds mark medians.",
        fontsize=10,
        color=STEEL,
    )
    for ax in (left, right):
        ax.set_ylim(4.5, -0.5)
        ax.set_yticks(range(5), labels if ax is left else [])
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#d9e2e8", lw=0.8)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.spines["bottom"].set_color("#c0cfd9")
        ax.tick_params(length=0, pad=7)
        ax.set_xlabel("Two-coordinate RMS error (arcsec)", labelpad=7)
    for j, key in enumerate(["T12", "Mayall"]):
        left.barh(
            np.arange(5) + (j - 0.5) * 0.32,
            ref.loc[names, key + "_rms"],
            height=0.27,
            label="T12 pair" if not j else "Mayall set",
            color=[TEAL, OCHRE][j],
        )
    left.set_xlim(0, 1.02)
    left.legend(
        ncol=1,
        loc="lower right",
        frameon=False,
        borderpad=0,
        handlelength=1,
        fontsize=9,
    )
    right.set_xlim(0, 1.85)
    right.set_xticks(np.arange(0, 1.81, 0.3))
    rng = np.random.default_rng(763)
    for i, k in enumerate(names):
        x = held.loc[held.model == k, "rms"].to_numpy()
        right.scatter(
            x,
            i + rng.uniform(-0.165, 0.165, len(x)),
            s=21,
            fc="#91b2c1",
            ec="white",
            linewidth=0.35,
        )
        right.scatter(
            [np.median(x)], [i], marker="D", s=49, fc=DARK, ec="white", linewidth=0.6
        )
    fig.text(
        0.055,
        0.015,
        "NOIRLab Astro Data Archive, programme 2013B-0270  •  Gaia DR3  •  ESA NEOCC  •  JPL Horizons #25  |  Retrospective comparison",
        color=STEEL,
        fontsize=9,
    )
    fig.savefig(ROOT / "archive_test.png", dpi=166)
    plt.close(fig)


if __name__ == "__main__":
    run()
