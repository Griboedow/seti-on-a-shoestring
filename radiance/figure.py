"""Read the public numerical outputs and draw a four-panel diagnostic."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter

from sources import ROOT

INK = "#142d47"
TEAL = "#007d78"
GOLD = "#b75115"
FAINT = "#e2e8ef"
GRAY = "#50677d"
VIOLET = "#7054a0"


def panel(ax, letter, title):
    ax.set_title(
        letter + "   " + title,
        color=INK,
        loc="left",
        fontweight="bold",
        fontsize=13.2,
        pad=12,
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=FAINT, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)


def colour(ax, fit):
    panel(ax, "A", "Too much W2 for 710 K grey grains")
    d = pd.read_csv(ROOT / "draws.csv.gz")
    ax.scatter(
        d.C3, d.C2, s=7, edgecolor="none", alpha=0.085, c=TEAL, label="Paired resamples"
    )
    x = np.array([1.7, 5.8])
    hot = pd.read_csv(ROOT / "hot.csv").set_index("faces")
    for f, c, ls, label in [
        (1, GOLD, "--", "1,004 K, one emitting face"),
        (4, GRAY, "-", "710 K, spherical grains"),
    ]:
        ax.plot(x, x * hot.loc[f, "max_W2_W3"], lw=1.8, color=c, ls=ls, label=label)
    ax.scatter(
        fit.loc[3, "cosine"],
        fit.loc[2, "cosine"],
        s=95,
        zorder=5,
        edgecolor="white",
        linewidth=1.5,
        c=INK,
    )
    ax.set(
        xlim=(1.9, 5.55),
        ylim=(0, 12.4),
        xlabel="W3 signed cosine (mJy)",
        ylabel="W2 signed cosine (mJy)",
    )
    ax.text(2.07, 11.06, "1,069 K for one temperature", color=INK, weight="bold")
    leg = ax.legend(
        frameon=True,
        fontsize=9.6,
        loc="lower right",
        facecolor="white",
        edgecolor="none",
        framealpha=0.95,
    )
    leg.legend_handles[0].set_alpha(1.0)


def spectra(ax, fit):
    panel(ax, "B", "Two temperatures fit W2 and W3 exactly")
    row = pd.read_csv(ROOT / "two_zones.csv").query("template=='median_bp_rp'").iloc[0]
    pos = np.arange(3)
    bands = [2, 3, 4]
    labels = [f"W{j}" for j in bands]
    mean = fit.loc[bands, "intercept"].to_numpy()
    star = np.array([row["star_" + key] for key in labels])
    trials = [
        ("Mean excess", mean - star, fit.loc[bands, "se_M"], TEAL, "o"),
        ("Signed cosine", fit.loc[bands, "cosine"], fit.loc[bands, "se_C"], GOLD, "s"),
    ]
    for j, (name, y, err, col, mark) in enumerate(trials):
        off = (j - 0.5) * 0.24
        ax.errorbar(
            pos + off,
            y,
            yerr=err,
            fmt=mark,
            ms=7,
            lw=1.5,
            capsize=4,
            color=col,
            label=name,
            zorder=3,
        )
    for j, key in enumerate(labels):
        for k, y in enumerate([row["mean_" + key] - star[j], row["varying_" + key]]):
            mid = j + (k - 0.5) * 0.24
            ax.plot(
                [mid - 0.09, mid + 0.09],
                [y, y],
                lw=2.2,
                color=INK,
                label="1,069 K + 380 K model" if j + k == 0 else None,
            )
    ax.set(ylim=(0, 10.3), xlim=(-0.48, 2.48), ylabel="Flux above both stars (mJy)")
    ax.set_xticks(pos, ["W2  ·  4.6 µm", "W3  ·  12 µm", "W4  ·  22 µm"])
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(
        [handles[i] for i in [1, 2, 0]],
        [labels[i] for i in [1, 2, 0]],
        fontsize=9.25,
        loc="upper center",
        ncol=3,
        frameon=False,
        columnspacing=1.2,
        handlelength=1.4,
    )


def trough(ax, fit):
    panel(ax, "C", "The W4 deficit is small in the individual scans")
    row = pd.read_csv(ROOT / "trough.csv").query("case=='any_control'").iloc[0]
    g = pd.read_csv(ROOT / "direct.csv").query("case=='any_control'")
    ax.axhline(0, color=INK, lw=1.45)
    ax.axhspan(-9, 0, color="#ffede0", alpha=0.8)
    p = np.linspace(0, 1, 401)
    coef = (
        np.array([-row.w2, -row.w3, 1.0])
        @ fit.loc[[2, 3, 4], ["cosine", "sine"]].to_numpy()
    )
    curve = (
        row.gap_mJy
        + coef[0] * (np.cos(2 * np.pi * p) + 1.0)
        + coef[1] * np.sin(2 * np.pi * p)
    )
    ax.plot(p, curve, color=VIOLET, lw=2, label="Harmonic fits")
    ax.errorbar(
        g.phase,
        g.flux_minus_floor_mJy,
        yerr=g.se_mJy,
        fmt="o",
        ms=5,
        capsize=3,
        color=INK,
        lw=1.2,
        label="Measured scans",
    )
    ax.text(0.034, -7.7, "Below the grey lower bound", color=GOLD, fontsize=10)
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=9.6)
    ax.set(
        xlabel="Orbital phase from white dwarf conjunction",
        ylabel="W4 minus lower bound (mJy)",
        xlim=(0, 1),
        ylim=(-9, 18),
    )


def distance(ax):
    panel(ax, "D", "Emissivity changes the inferred distance")
    g = pd.read_csv(ROOT / "grains.csv")
    hot = pd.read_csv(ROOT / "hot.csv").set_index("faces")
    r = pd.read_csv(ROOT / "radius.csv").query("faces==4").set_index("zone")
    edge = hot.loc[4, "edge_au"]
    ax.set_xscale("log")
    ax.set(
        xlim=(0.008, 0.24),
        ylim=(-0.64, 4.94),
        xlabel="Distance from the binary centre (AU)",
    )
    ax.axvspan(0.008, edge, color="#e8eef5")
    ax.axvline(edge, ls="--", lw=1.8, c=GRAY)
    ax.text(edge * 1.07, 4.46, "Stability scale   0.0207 AU", color=GRAY, fontsize=10.4)
    for j, tag in [(4, "hot"), (0, "cold_limit")]:
        x = r.loc[tag, "max_radius_au" if j else "min_radius_au"]
        ax.annotate(
            "",
            xy=(0.0083 if j else 0.23, j),
            xytext=(x, j),
            arrowprops={"arrowstyle": "->", "color": GOLD, "lw": 2.6},
        )
        ax.scatter(x, j, c=GOLD, s=36, zorder=4)
    for j, q in [(3, g.iloc[2]), (2, g.iloc[3])]:
        ax.plot(
            [q.r_variable_inner_au, q.r_variable_outer_au],
            [j, j],
            lw=4,
            color=TEAL,
            solid_capstyle="round",
        )
        ax.scatter(
            q.r_variable_average_au, j, s=65, color=TEAL, edgecolor="white", zorder=4
        )
    ax.plot(
        r.loc["stationary", ["min_radius_au", "max_radius_au"]],
        [1, 1],
        color=VIOLET,
        lw=4,
        solid_capstyle="round",
    )
    ax.set_yticks(
        range(5),
        [
            "Cold if W4 holds",
            "Steady 380 K",
            "496 K, β = 2",
            "667 K, β = 1",
            "Hot if grey",
        ],
    )
    ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.04, 0.08, 0.16]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    ax.xaxis.set_minor_locator(FixedLocator([]))


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "axes.labelcolor": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.edgecolor": "#b9c9d7",
            "text.color": INK,
            "axes.labelpad": 6.0,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0))
    fig.subplots_adjust(
        left=0.077, right=0.977, top=0.828, bottom=0.105, hspace=0.48, wspace=0.31
    )
    fig.text(
        0.078,
        0.937,
        "LHS 1817    /    How much can changing the visible area explain?",
        fontsize=20.2,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.078,
        0.894,
        "March 2010   ·   12 simultaneous WISE scans   ·   Fixed 7.44-hour orbit   ·   Conditional tests of thermal emission",
        fontsize=12,
        color=GRAY,
    )
    f = (
        pd.read_csv(ROOT / "fits.csv")
        .query("run=='four' and subset=='common' and method=='primary'")
        .set_index("band")
    )
    colour(axes[0, 0], f)
    spectra(axes[0, 1], f)
    trough(axes[1, 0], f)
    distance(axes[1, 1])
    fig.text(
        0.076,
        0.019,
        "B uses the stellar fluxes in the two-zone example.   C allows all 35 reference colours.   D assumes exposed spherical grains with a 2 µm knee for β > 0.",
        fontsize=9.3,
        color=GRAY,
    )
    fig.savefig(ROOT / "radiance.png", dpi=132, facecolor="white")


if __name__ == "__main__":
    main()
