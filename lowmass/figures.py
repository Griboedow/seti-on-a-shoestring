"""Figures for the independent WISE epoch and the differential SPHEREx spectra."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from forecast import ROOT, calibration, trend
from september import F_TARGET, FOLDER, NO_EXCESS, positions

INK = "#192e43"
TEAL = "#007d7d"
ORANGE = "#c15217"
GREY = "#5d7080"
COLORS = {"dr1": TEAL, "qr3": ORANGE}
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.labelcolor": INK,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "text.color": INK,
        "axes.edgecolor": "#9aa9b3",
        "xtick.color": INK,
        "ytick.color": INK,
        "legend.frameon": False,
        "axes.titlesize": 12,
        "figure.dpi": 135,
    }
)


def stamp(phase, sel):
    a, h = fits.getdata(FOLDER / f"phase{phase}_int.fits", header=True)
    w = WCS(h).celestial
    target = positions().iloc[0]
    cx, cy = w.all_world2pix([[target.ra, target.dec]], 0)[0]
    u, v = round(cx), round(cy)
    pix = a[v - 60 : v + 61, u - 60 : u + 61].astype(float)
    y, x = np.mgrid[-14:15, -14:15]
    r = 1.375 * np.hypot(x, y)
    g = np.exp(-4 * np.log(2) * (r / 6.5) ** 2)
    kernel = (g - g[r <= 18].mean()) * (r <= 18)
    kernel /= np.sum(kernel * g)
    z = fftconvolve(pix, kernel, mode="same")
    north, east = np.meshgrid(
        np.linspace(-28, 28, 141), np.linspace(28, -28, 141), indexing="ij"
    )
    sky = np.column_stack(
        [
            target.ra + east.ravel() / 3600 / np.cos(np.deg2rad(target.dec)),
            target.dec + north.ravel() / 3600,
        ]
    )
    px, py = w.all_world2pix(sky, 0).T
    grid = map_coordinates(z, [py - v + 60, px - u + 60], order=1).reshape(north.shape)
    return (grid - sel.median_blank_DN) / sel.scale_DN_per_mJy


def wise():
    q = (
        pd.read_csv(ROOT / "wise_summary.csv")
        .query("mode=='gaussian_6.5'")
        .set_index("phase")
    )
    v = pd.read_csv(ROOT / "wise_blanks.csv").query("used and phase==3")[
        "gaussian_6.5_mJy"
    ]
    visits = pd.read_csv(ROOT / "wise_visits.csv")
    fig = plt.figure(figsize=(11.6, 4.35))
    grid = fig.add_gridspec(
        1,
        3,
        width_ratios=[1, 1, 1.4],
        left=0.065,
        right=0.985,
        wspace=0.31,
        bottom=0.22,
        top=0.81,
    )
    maps = []
    for i, phase in enumerate((4, 3)):
        ax = fig.add_subplot(grid[i])
        maps.append(ax)
        y = q.loc[phase]
        field = stamp(phase, y)
        im = ax.imshow(
            field,
            origin="lower",
            extent=(28, -28, -28, 28),
            vmin=-3,
            vmax=10,
            cmap="magma",
            interpolation="bilinear",
        )
        for s in [-1, 1]:
            ax.plot([4 * s, 10 * s], [0, 0], lw=1, c="cyan")
            ax.plot([0, 0], [4 * s, 10 * s], lw=1, c="cyan")
        avg = visits.loc[visits.phase == phase, "mjd"].median()
        ax.set_title(
            f"{Time(avg, format='mjd').iso[:10]}  ·  {phase} bands", loc="left", pad=10
        )
        ax.text(
            0.05,
            0.06,
            f"{y.target_mJy:.2f} mJy",
            transform=ax.transAxes,
            color="white",
            weight="bold",
            bbox={"facecolor": "#1c2447", "edgecolor": "none", "alpha": 0.8, "pad": 3},
        )
        ax.set_xticks([20, 0, -20])
        ax.set_yticks([-20, 0, 20])
        if i == 0:
            ax.set_ylabel("North offset (arcsec)")
        ax.set_xlabel("East offset (arcsec)")
    cax = fig.add_axes([0.09, 0.062, 0.43, 0.028])
    fig.colorbar(
        im,
        cax=cax,
        orientation="horizontal",
        label="Filtered W3 intensity (mJy)",
        ticks=[-2, 0, 2, 4, 6, 8, 10],
    )
    ax = fig.add_subplot(grid[2])
    ax.set_title("September background test", loc="left", pad=10)
    r = q.loc[3]
    b = NO_EXCESS + v
    xmin = min(np.quantile(b, 0.002), r.target_mJy - 2)
    xmax = max(np.quantile(b, 0.998), F_TARGET + 2, r.target_mJy + 1)
    bins = np.linspace(xmin, xmax, 33)
    ax.hist(
        b,
        bins=bins,
        color="#cad7dd",
        edgecolor="white",
        lw=0.5,
        label="Photospheres + local blanks",
    )
    ax.axvline(F_TARGET, ymax=0.72, c=INK, lw=1.7, ls="--", label="2010 AllWISE value")
    ax.axvline(r.target_mJy, ymax=0.72, c=ORANGE, lw=2.2, label="September measurement")
    ax.set(xlabel="Nominal W3 flux density (mJy)", ylabel="Number of blank positions")
    ax.legend(
        loc="upper left",
        fontsize=8.7,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.99,
    )
    ax.set_ylim(0, ax.get_ylim()[1] * 1.4)
    fig.text(
        0.065,
        0.935,
        "WISE at 12 µm  /  One position, two observing seasons",
        fontsize=16,
        weight="bold",
    )
    fig.savefig(ROOT / "return.png", dpi=180, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def spectra():
    q = pd.read_csv(ROOT / "paired.csv").query("use and wave>=3.10")
    same = pd.read_csv(ROOT / "simultaneous.csv").query("use_twin")
    controls = (
        pd.read_csv(ROOT / "summary.csv").query("window=='D6'").set_index("group")
    )
    fig = plt.figure(figsize=(11.5, 7.05))
    grid = fig.add_gridspec(
        2,
        2,
        left=0.085,
        right=0.97,
        wspace=0.31,
        bottom=0.12,
        top=0.86,
        hspace=0.50,
        height_ratios=[1.17, 1],
    )
    top = fig.add_subplot(grid[0, :])
    top.set_title("A   Same-frame comparison scaled by 2MASS Ks", loc="left")
    x = np.linspace(3.08, 5.02, 301)
    cal = calibration()
    for axis in [top]:
        axis.axhline(0, color=GREY, lw=0.85)
        axis.fill_between(
            x,
            trend(x, 301.7, cal),
            trend(x, 346.4, cal),
            color="#ecd273",
            alpha=0.65,
            label="W3 prediction, 302–346 K",
        )
    for rel, g in q.groupby("release"):
        top.scatter(
            g.wave,
            g.excess,
            s=20,
            color=COLORS[rel],
            alpha=0.68,
            label=rel.upper(),
            edgecolor="none",
        )
    top.set(
        xlim=(3.07, 5.04), xlabel="Wavelength (µm)", ylabel="Additional pair flux (mJy)"
    )
    top.legend(
        ncol=3,
        loc="upper left",
        fontsize=9,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.96,
    )
    top.grid(axis="y", alpha=0.15)
    ax = fig.add_subplot(grid[1, 0])
    ax.set_title("B   Scaling by simultaneous D3 light", loc="left")
    ax.axhline(0, color=GREY, lw=0.85)
    x = np.linspace(4.743, 4.985, 201)
    ax.fill_between(
        x, trend(x, 301.7, cal), trend(x, 346.4, cal), color="#ecd273", alpha=0.65
    )
    for rel, g in same.groupby("release"):
        ax.scatter(
            g.pair_wave_6,
            g.twin_total_extra,
            s=35,
            color=COLORS[rel],
            label=rel.upper(),
            edgecolor="white",
            lw=0.5,
        )
    ax.set(
        xlabel="D6 wavelength (µm)",
        ylabel="Additional pair flux (mJy)",
        xlim=(4.741, 4.986),
    )
    ax.grid(axis="y", alpha=0.15)
    ax = fig.add_subplot(grid[1, 1])
    ax.set_title("C   Controls at 4.45–4.98 µm", loc="left")
    columns = ["excess", "aperture_excess", "check_excess", "gaia"]
    labels = ["Primary fit", "Aperture", "Fainter star", "Color transfer"]
    ax.axvspan(controls.cool.min(), controls.warm.max(), color="#ecd273", alpha=0.65)
    for rel, offset in [("dr1", 0.125), ("qr3", -0.125)]:
        row = controls.loc[rel]
        x = row[columns].to_numpy(dtype=float)
        ax.scatter(
            x,
            np.arange(len(columns)) + offset,
            s=34,
            color=COLORS[rel],
            edgecolor="white",
            lw=0.55,
            label=rel.upper(),
        )
    ax.set_yticks(range(len(labels)), labels=labels, fontsize=9)
    ax.set(
        xlabel="Median additional pair flux (mJy)", xlim=(0, 2.25), ylim=(3.53, -0.57)
    )
    ax.grid(axis="x", alpha=0.17)
    fig.text(
        0.085,
        0.948,
        "Gaia DR3 2981818948336660224  /  Short-wavelength excess",
        fontsize=16,
        weight="bold",
    )
    fig.text(
        0.085,
        0.905,
        "Both close sources are included. The comparison star is 4.6 arcmin away.",
        fontsize=10,
        color=GREY,
    )
    fig.savefig(ROOT / "spectra.png", dpi=180, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def side():
    f = pd.read_csv(ROOT / "blend_colors.csv").query("ref=='twin'")
    q = pd.read_csv(ROOT / "blend_checks.csv").query("use and source!='pair'")
    t = pd.read_csv(ROOT / "moments.csv").query("radius==2.5")
    c = pd.read_csv(ROOT / "moment_controls.csv").query(
        "source!='pair' and radius==2.5 and n>=3"
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.35))
    fig.subplots_adjust(left=0.095, right=0.985, wspace=0.25, top=0.75, bottom=0.18)
    fig.text(
        0.04,
        0.925,
        "Where does the extra light near 5 µm come from?",
        fontsize=16,
        weight="bold",
    )
    fig.text(
        0.04,
        0.84,
        "Small colored points are exposures. Diamonds show their medians. Gray points are medians for field controls.",
        color=GREY,
    )
    names = [
        "A   Change in neighbor’s light fraction",
        "B   Motion of the center of light",
    ]
    labels = [
        "D6 minus D3  (percentage points)",
        "D6 minus D3  (arcsec along the pair)",
    ]
    for j, ax in enumerate(axes):
        ax.set_title(names[j], loc="left", pad=10)
        ax.axvline(0, ymin=0.11, color=GREY, lw=0.9, ls="--", zorder=0)
        ax.grid(axis="x", alpha=0.12)
        for k, r in enumerate(["dr1", "qr3"]):
            if j == 0:
                x = f.loc[f.release == r, "fraction_change"] * 100
                ctl = q.loc[q.release == r, "median"] * 100
            else:
                x = t.loc[t.release == r, "delta_arcsec"]
                ctl = c.loc[c.release == r, "median"]
            y = 1 - k
            for b, d, col in [(x, 0.12, COLORS[r]), (ctl, -0.15, "#8699a7")]:
                # Fixed vertical offsets keep coincident horizontal measurements visible.
                jitter = 0.075 * np.sin(np.arange(len(b)) * 2.4)
                ax.scatter(
                    b,
                    y + d + jitter,
                    color=col,
                    s=29,
                    alpha=0.72,
                    edgecolor="white",
                    lw=0.4,
                    zorder=2,
                )
            ax.scatter(
                x.median(),
                y + 0.12,
                marker="D",
                s=92,
                color=COLORS[r],
                edgecolor="white",
                lw=1,
                zorder=3,
            )
        ax.set(
            ylim=(-0.57, 1.51),
            yticks=[0, 1],
            yticklabels=["QR3", "DR1"],
            xlabel=labels[j],
        )
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=8)
        ax.text(
            0.01,
            0.035,
            "← Toward target",
            fontsize=9,
            transform=ax.transAxes,
            color=GREY,
        )
        ax.text(
            0.99,
            0.035,
            "Toward neighbor →",
            fontsize=9,
            ha="right",
            transform=ax.transAxes,
            color=GREY,
        )
    fig.savefig(ROOT / "side.png", dpi=180, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


if __name__ == "__main__":
    wise()
    spectra()
    side()
