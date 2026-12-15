"""Render held-out target slopes, masked comparison stars, and an unaltered control."""

import argparse

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from panels import load
from select_field import ROOT
from series import save, target_quarter

INK = "#162F44"
GRAY = "#486374"
BLUE = "#156589"
RED = "#B94425"
GREEN = "#14765D"
PAL = ["#DDEAF2", "#FBDFD3"]
plt.rcParams.update(
    {
        "font.size": 10.1,
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.edgecolor": "#9EAEB5",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "figure.facecolor": "white",
    }
)


def signal():
    frame = pd.read_csv(ROOT / "paired_profiles.csv").query("field=='PDC'")
    forecasts = pd.read_csv(ROOT / "paired_arms.csv").query("field=='PDC'")
    arm = pd.read_csv(ROOT / "arms.csv").query(
        "field=='PDC' and group=='local' and source=='median_ppm' and mask=='matched'"
    )
    fig, axes = plt.subplots(2, 2, figsize=(11.9, 8.35), height_ratios=[1.10, 1.0])
    fig.subplots_adjust(
        left=0.091, right=0.97, bottom=0.114, top=0.794, wspace=0.25, hspace=0.48
    )
    fig.text(
        0.055,
        0.939,
        "Kepler-27   /   How a falling light curve can mimic a pulse",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.055,
        0.893,
        "The two windows sit on opposite sides of a masked transit. A straight trend added to other stars reproduces both signs.",
        color=GRAY,
        fontsize=10.6,
    )
    fig.legend(
        handles=[
            Line2D([], [], marker="o", ms=5, color=GRAY, lw=0, label="Kepler-27"),
            Line2D(
                [],
                [],
                color=GREEN,
                lw=1.7,
                ls="--",
                label="Trend from outside the windows",
            ),
            Patch(facecolor="#E7EAED", label="Masked transit"),
            Patch(facecolor=PAL[0], label="Earlier comparison"),
            Patch(facecolor=PAL[1], label="Later prediction"),
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.515, 0.87),
        ncol=5,
        fontsize=9.6,
        handlelength=1.65,
        columnspacing=1.45,
    )
    for col, (n, ep) in enumerate([(10, 3), (15, 10)]):
        ax = axes[0, col]
        u = frame[frame.quarter == n]
        x = u.cadenceno.to_numpy()
        for key, color in zip(("masked", "earlier", "later"), ["#E7EAED", *PAL]):
            ok = u[key].to_numpy() > 0
            ax.axvspan(x[ok].min() - 0.5, x[ok].max() + 0.5, color=color, zorder=0)
        ax.plot(x, u.line_ppm / 1.0e4, color=GREEN, lw=1.75, ls="--")
        ax.scatter(
            x[u.good],
            u.loc[u.good, "flux_ppm"] / 1.0e4,
            s=13,
            color=GRAY,
            lw=0,
            zorder=3,
        )
        ax.scatter(
            x[u.training],
            u.loc[u.training, "flux_ppm"] / 1.0e4,
            s=13,
            color=GREEN,
            lw=0,
            zorder=4,
        )
        for key, color in [("earlier", BLUE), ("later", RED)]:
            v = u[(u[key] > 0) & u.good]
            ax.scatter(
                v.cadenceno, v.flux_ppm / 1.0e4, s=23, color=color, lw=0, zorder=5
            )
        ax.set_title(
            f"Quarter {n}   ·   channel {24 if n == 10 else 40}",
            weight="bold",
            loc="left",
            fontsize=11.4,
            pad=7,
        )
        ax.set_xlabel("Absolute Kepler cadence number")
        ax.set_xlim(x.min() - 2, x.max() + 2)
        ax.xaxis.set_major_locator(MaxNLocator(6))
        ax.ticklabel_format(useOffset=False, style="plain")
        if col == 0:
            ax.set_ylabel("Flux vs. quarter median (%)")
        ax.grid(axis="y", lw=0.55, color="#CAD7DD")
        ax = axes[1, col]
        v = forecasts[forecasts.quarter == n].sort_values("first")
        xx = np.arange(2)
        measured = v.observed_ppm.to_numpy()
        predicted = v.inject_masked_p50.to_numpy()
        other = v.inject_quality_p50.to_numpy()
        local = np.array(
            [
                arm.loc[arm.episode.eq(ep - 1), "second"].iloc[0] / v.weight.iloc[0],
                arm.loc[arm.episode.eq(ep), "direct"].iloc[0] / v.weight.iloc[1],
            ]
        )
        ax.axhline(0, color="#7E949F", lw=0.95, zorder=1)
        ax.bar(
            xx - 0.22,
            measured,
            width=0.205,
            color=INK,
            label="Kepler-27 residual",
            zorder=2,
        )
        ax.bar(
            xx,
            predicted,
            width=0.205,
            color=GREEN,
            label="Added trend, transit masked",
            zorder=2,
        )
        ax.errorbar(
            xx,
            predicted,
            yerr=np.vstack(
                [
                    predicted - v.inject_masked_p10.values,
                    v.inject_masked_p90.values - predicted,
                ]
            ),
            fmt="none",
            ecolor=INK,
            elinewidth=1.15,
            capsize=3,
            zorder=4,
        )
        ax.bar(
            xx + 0.22,
            other,
            width=0.205,
            color="#BD823F",
            label="Added trend, quality cuts only",
            zorder=2,
        )
        ax.scatter(
            xx + 0.22,
            local,
            s=37,
            marker="D",
            edgecolor="white",
            lw=0.7,
            c=BLUE,
            zorder=5,
            label="Local median, no injection",
        )
        ax.set_xticks(xx, ["Earlier comparison", "Later prediction"])
        ax.set_xlim(-0.48, 1.48)
        ax.set_ylim(-1340, 1570)
        ax.set_yticks([-1000, -500, 0, 500, 1000, 1500])
        ax.grid(axis="y", lw=0.55, color="#D1DCE2")
        if col == 0:
            ax.set_ylabel("Weighted residual (ppm)")
        ax.set_title(
            "After 49-cadence median subtraction",
            weight="bold",
            fontsize=10.7,
            loc="left",
            pad=6,
        )
        for i, value in enumerate(measured):
            ax.text(
                i - 0.22,
                value + np.sign(value) * 42,
                f"{value:+.0f}",
                ha="center",
                va="bottom" if value > 0 else "top",
                fontsize=9.4,
                color=INK,
            )
    handles, labels = axes[1, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        ncol=4,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.51, 0.036),
        fontsize=9.4,
        columnspacing=1.5,
    )
    fig.text(
        0.055,
        0.016,
        "Green points set the trend. Whiskers span the 10th to 90th percentiles across real comparison stars. No pulse was injected.",
        fontsize=9.35,
        color=GRAY,
    )
    fig.savefig(ROOT / "transplant.png", dpi=165)
    plt.close(fig)


def control_data():
    q = target_quarter(10)
    p = load("far_relay", 10)
    kic = 2302548
    i = int(np.flatnonzero(p["kic"] == kic)[0])
    y = p["PDC"][i]
    valid = p["own"][i] & q.raw["valid"]
    masked = valid & ~q.raw["occult"]
    info = {
        "cadenceno": q.cad,
        "kic": kic,
        "original": np.where(valid, y, np.nan),
        "hidden": q.raw["occult"],
        "direct": q.weights[3][0],
    }
    for key, good in [("quality", valid), ("transit", masked)]:
        smooth = (
            pd.Series(np.where(good, y, np.nan))
            .rolling(49, center=True, min_periods=7)
            .median()
            .to_numpy()
        )
        info[key + "_baseline"] = smooth
        info[key + "_residual"] = np.where(good, y - smooth, np.nan)
    f = pd.DataFrame(info)
    f = f[f.cadenceno.between(42004, 42097)]
    save(f, "example.csv")


def example():
    f = pd.read_csv(ROOT / "example.csv")
    v = (
        pd.read_csv(ROOT / "counterfactual.csv")
        .query("kic==2302548 and episode==3")
        .iloc[0]
    )
    fig, axes = plt.subplots(
        2, 1, figsize=(10.8, 6.6), height_ratios=[1.15, 1.0], sharex=True
    )
    fig.subplots_adjust(left=0.123, right=0.965, top=0.797, bottom=0.17, hspace=0.105)
    fig.text(
        0.056,
        0.928,
        "A false brightening on another star   /   KIC 2302548",
        fontsize=16.2,
        weight="bold",
    )
    fig.text(
        0.056,
        0.874,
        "The observed flux is identical in both reductions. Only the dates hidden from the running median change.",
        fontsize=10.4,
        color=GRAY,
    )
    use = f.direct > 0
    x = f.cadenceno
    for ax in axes:
        ax.axvspan(
            x[f.hidden].min() - 0.5, x[f.hidden].max() + 0.5, color="#E2E8EB", zorder=0
        )
        ax.axvspan(x[use].min() - 0.5, x[use].max() + 0.5, color=PAL[1], zorder=0)
        ax.set_xlim(x.min(), x.max())
        ax.grid(axis="y", lw=0.55, color="#C7D3D7")
    axes[0].plot(x, f.original / 1.0e4, "o", ms=3.5, color="#617785", zorder=2, lw=0)
    for key, c, title in [
        ("quality", BLUE, "Quality only"),
        ("transit", RED, "With the Kepler-27 transit mask"),
    ]:
        axes[0].plot(
            x, f[key + "_baseline"] / 1.0e4, color=c, lw=2.2, label=title, zorder=3
        )
        axes[1].plot(x, f[key + "_residual"], color=c, lw=1.0, marker="o", ms=3.1)
    axes[0].set_ylabel("Relative PDC flux (%)")
    axes[1].set_ylabel("Residual (ppm)")
    axes[1].axhline(0, lw=0.8, color=GRAY, zorder=1)
    axes[1].set_xlabel("Absolute Kepler cadence number   ·   Q10")
    axes[1].ticklabel_format(useOffset=False, style="plain")
    axes[0].legend(loc="lower left", frameon=True, fontsize=9.1, facecolor="white")
    axes[0].text(
        0.985,
        0.902,
        "Same exposures   ·   window 42060–42067",
        ha="right",
        transform=axes[0].transAxes,
        fontsize=9.5,
        color=INK,
    )
    fig.text(
        0.057,
        0.062,
        f"Mean in the highlighted window   ·   {v.quality_direct_ppm:+.0f} ppm with quality cuts, {v.matched_direct_ppm:+.0f} ppm after adding the mask. No flux was injected.",
        fontsize=10.1,
        color=INK,
    )
    fig.text(
        0.057,
        0.024,
        "This distant comparison was selected after inspecting the control contrasts. The gray interval shows the added transit mask.",
        fontsize=9.0,
        color=GRAY,
    )
    fig.savefig(ROOT / "example.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    if args.rebuild or not (ROOT / "example.csv").exists():
        control_data()
    signal()
    example()
