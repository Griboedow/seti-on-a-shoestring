"""Build the four-panel overview from the public result tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from flare import EVENT
from sources import CA, tracks

INK = "#172e43"
SLATE = "#52697b"
TEAL = "#007d78"
GOLD = "#b34722"
VIOLET = "#795395"
GREY = "#b8c5d0"


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.2,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "xtick.color": SLATE,
            "ytick.color": SLATE,
            "text.color": INK,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": GREY,
            "axes.grid": True,
            "grid.color": "#e6ecf0",
            "grid.linewidth": 0.75,
            "axes.axisbelow": True,
        }
    )
    ha = pd.read_csv("halpha.csv")
    ep = pd.read_csv("epochs.csv")
    coef = pd.read_csv("calcium.csv")
    lc = pd.read_csv("photometry.csv").query("eligible")
    lines = pd.read_csv("event_profiles.csv")
    h = ep[ep.transit_id == EVENT].iloc[0]
    phot = lc[lc.transit_id == EVENT].iloc[0]
    fig, ax = plt.subplots(2, 2, figsize=(12.7, 8.5))
    fig.subplots_adjust(
        left=0.085, right=0.974, bottom=0.115, top=0.815, wspace=0.265, hspace=0.49
    )
    fig.text(
        0.055,
        0.939,
        "Hydrogen emission follows the M dwarf in LHS 1817",
        fontsize=20.5,
        weight="bold",
    )
    fig.text(
        0.056,
        0.893,
        "One Gaia visit dominates the weak calcium modulation. The same visit shows no unusual broadband flare.",
        fontsize=11.6,
        color=SLATE,
    )
    p = np.linspace(0, 1, 501)
    m, w = tracks(p)
    a = ax[0, 0]
    a.set_title(
        "A   Three Hα velocities, 2013–2015",
        loc="left",
        weight="bold",
        pad=12,
        fontsize=12,
    )
    a.plot(p, m, lw=2.3, color=TEAL, label="M dwarf")
    a.plot(p, w, lw=1.65, ls="--", color=VIOLET, label="Companion model")
    a.scatter(
        ha.phase, ha.ha_kms, c=GOLD, s=67, edgecolor="white", lw=1, zorder=4, label="Hα"
    )
    a.set(
        xlim=(0, 1),
        ylim=(-182, 175),
        xlabel="Orbital phase",
        ylabel="Radial velocity (km/s)",
    )
    a.legend(
        frameon=False,
        loc="lower right",
        fontsize=9.0,
        ncols=1,
        borderaxespad=0.55,
        handlelength=2.2,
    )
    a.annotate(
        "LAMOST",
        (0.225, -122),
        (0.075, -43),
        arrowprops={"arrowstyle": "-", "color": GOLD},
        color=GOLD,
        fontsize=9.4,
    )
    a.annotate(
        "FAST",
        (0.894, 68),
        (0.887, 118),
        arrowprops={"arrowstyle": "-", "color": GOLD},
        color=GOLD,
        fontsize=9.4,
    )
    a = ax[0, 1]
    a.set_title(
        "B   Gaia Ca II core contrast, 2014–2019",
        loc="left",
        weight="bold",
        pad=12,
        fontsize=12,
    )
    a.axhline(0, color=SLATE, lw=0.8)
    a.scatter(
        ep.phase,
        ep.m_contrast * 100,
        facecolor="#527394",
        s=24,
        alpha=0.72,
        edgecolor="none",
    )
    a.scatter(
        [h.phase], [h.m_contrast * 100], s=82, color=GOLD, edgecolor="white", zorder=4
    )
    a.axvline(0.95, color=GREY, ls="--", lw=1.5)
    b = coef.estimate[:2].to_numpy()
    angle = 2 * np.pi * (p - 0.95)
    angle0 = 2 * np.pi * (ep.phase - 0.95)
    amp = b[0] * np.cos(angle) + b[1] * np.sin(angle)
    off = np.average(
        b[0] * np.cos(angle0) + b[1] * np.sin(angle0),
        weights=1.0 / ep.groupby("group").transit_id.transform("size"),
    )
    a.plot(p, (amp - off) * 100, color=TEAL, lw=2.1, label="First harmonic")
    a.set(
        xlim=(0, 1),
        ylim=(-9, 25),
        xlabel="Orbital phase",
        ylabel="M-frame contrast (%)",
    )
    a.annotate(
        "11 Feb 2018   +21.5%",
        (h.phase, 0.2148 * 100),
        (0.38, 20.8),
        color=GOLD,
        fontsize=9.8,
        arrowprops={"arrowstyle": "-", "color": GOLD},
    )
    a.text(0.03, 14.4, "Cosine at infrared phase 0.95", fontsize=9.4, color=SLATE)
    a.text(0.03, 10.6, "+1.13 ± 1.14%", fontsize=12, color=TEAL, weight="bold")
    a = ax[1, 0]
    a.set_title(
        "C   Three line peaks in the selected visit",
        loc="left",
        weight="bold",
        pad=12,
        fontsize=12,
    )
    a.axvline(0, lw=1.4, color=SLATE, ls="--")
    a.axvline(h.opposite_kms - h.m_kms, lw=1.4, color=VIOLET, ls=":")
    for c, col in zip(CA, [TEAL, GOLD, "#5878ab"]):
        a.plot(
            lines.velocity,
            100 * lines[f"excess_{c}"],
            lw=1.45,
            color=col,
            label=f"{c:.3f} nm",
        )
    a.set(
        xlim=(-160, 160),
        ylim=(-21, 57),
        xlabel="Velocity relative to M dwarf (km/s)",
        ylabel="Ca II excess (%)",
    )
    a.text(-98, 49, "Companion", ha="center", color=VIOLET, fontsize=9)
    a.text(0, 49, "M dwarf", ha="center", color=SLATE, fontsize=9)
    a.legend(loc="upper right", frameon=False, fontsize=8.5, handlelength=1.4)
    a = ax[1, 1]
    a.set_title(
        "D   Broadband test in the same visit",
        loc="left",
        weight="bold",
        pad=12,
        fontsize=12,
    )
    a.axhline(3.0, ls="--", lw=1, color=TEAL)
    a.axvline(3.0, ls="--", lw=1, color=TEAL)
    a.scatter(
        lc.g_scaled,
        lc.colour_scaled,
        s=22,
        color="#527394",
        alpha=0.7,
        edgecolor="none",
    )
    a.scatter(
        phot.g_scaled, phot.colour_scaled, s=82, color=GOLD, edgecolor="white", zorder=3
    )
    a.annotate(
        "Selected visit\nRank 13 of 96",
        (phot.g_scaled, phot.colour_scaled),
        (1.72, -1.62),
        color=GOLD,
        weight="bold",
        fontsize=9.4,
        arrowprops={"arrowstyle": "-", "color": GOLD},
    )
    xmax = max(4, lc.g_scaled.max() + 0.5)
    ymax = max(4, lc.colour_scaled.max() + 0.5)
    a.fill_between([3, xmax], 3, ymax, color=TEAL, alpha=0.12)
    a.set(
        xlim=(min(-3.2, lc.g_scaled.min() - 0.35), xmax),
        ylim=(min(-3.2, lc.colour_scaled.min() - 0.35), ymax),
        xlabel="G residual (robust scales)",
        ylabel="BP/RP residual (robust scales)",
    )
    a.text(
        0.024,
        0.91,
        "Both must exceed 3",
        transform=a.transAxes,
        fontsize=9.6,
        color=TEAL,
    )
    fig.text(
        0.055,
        0.035,
        "Temperatures and field strengths are unconstrained. All these observations postdate the 2010 infrared signal.",
        fontsize=10,
        color=SLATE,
    )
    fig.savefig("lines.png", dpi=163, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
