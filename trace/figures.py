"""Diagnostic figures from the derived tables. No archive access."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from predict import ROOT, STEP, F

INK = "#192d43"
MID = "#456174"
BLUE = "#2166ac"
TEAL = "#008779"
RUST = "#bc4c28"
GRAY = "#c8d3de"
TINT = "#ecf2f6"


def style():
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": GRAY,
            "xtick.color": MID,
            "ytick.color": MID,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "legend.frameon": False,
            "axes.grid": False,
            "font.family": "DejaVu Sans",
            "axes.axisbelow": True,
        }
    )


def panel(ax, text):
    ax.set_title(text, fontsize=12, loc="left")
    ax.grid(axis="y", color=TINT, lw=1.0)


def nearby():
    profile = pd.read_csv(ROOT / "off_profile.csv")
    spectra = pd.read_csv(ROOT / "off_spectra.csv")
    curves = pd.read_csv(ROOT / "comb_local_curves.csv")
    stats = pd.read_csv(ROOT / "comb_local_power.csv")
    wide = pd.read_csv(ROOT / "off_wide.csv")
    fig = plt.figure(figsize=(12, 8.5))
    g = fig.add_gridspec(
        2,
        6,
        height_ratios=(1.0, 1.16),
        left=0.075,
        right=0.972,
        top=0.839,
        bottom=0.115,
        wspace=0.75,
        hspace=0.56,
    )
    fig.text(
        0.073,
        0.945,
        "HIP 13402   /   Two tests of the local radio background",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.074,
        0.902,
        "Upper panels use channels outside ±12 kHz of MLc1. Lower panels revisit two comparison pointings at the measured line width.",
        color=MID,
        fontsize=10.4,
    )
    for j in range(3):
        q = curves[curves.scan == 2 * j]
        d = stats[(stats.scan == 2 * j) & (stats.half == 1)].iloc[0]
        ax = fig.add_subplot(g[0, 2 * j : 2 * j + 2])
        panel(ax, f"{chr(65 + j)}   Target visit {j + 1}")
        ax.plot(q.rate, q.lower / q.lower.max(), color=BLUE, lw=1.6, label="Lower half")
        ax.plot(q.rate, q.upper / q.upper.max(), color=TEAL, lw=1.8, label="Upper half")
        ax.axvspan(
            min(d.v_A, d.v_B),
            max(d.v_A, d.v_B),
            color=INK,
            alpha=0.16,
            label="Clocks A and B",
        )
        ax.axvline(d.v_same, color=RUST, ls="--", lw=1.6, label="MLc1")
        ax.annotate(
            f"{d.v_same:.2f}",
            (d.v_same, 0.99),
            xytext=(-5, 0),
            textcoords="offset points",
            ha="right",
            va="top",
            color=RUST,
            fontsize=9,
        )
        ax.set_ylim(0, 1.08)
        ax.set_xlim(-1.85, 0.65)
        ax.set_xlabel("Clock drift (Hz/s)")
        if j == 0:
            ax.set_ylabel("Relative 1 kHz comb power")
        if j == 2:
            ax.legend(
                loc="lower right",
                fontsize=8,
                ncol=1,
                facecolor="white",
                frameon=True,
                framealpha=0.9,
                edgecolor="none",
            )
    ax = fig.add_subplot(g[1, :3])
    panel(ax, "D   Average measured power away from target")
    for scan, name, color in [
        (1, "HIP 12402  ·  6.94° away", BLUE),
        (3, "HIP 12482  ·  5.42° away", TEAL),
    ]:
        q = spectra[(spectra.scan == scan) & (spectra.model == "chord")]
        z = gaussian_filter1d(q["mean"].to_numpy(), 22 / STEP)
        ax.plot(q.offset_hz, 100 * z, label=name, color=color, lw=1.6)
    ax.axvline(0, color=RUST, ls="--", lw=1.3, ymax=0.865)
    ax.axhline(0, color=GRAY, lw=1.0)
    ax.set_xlim(-500, 500)
    ax.set_xlabel("Offset from ON prediction (Hz)")
    ax.set_ylabel("Power relative to outer wings (%)")
    ax.margins(y=0.25)
    ax.legend(
        loc="upper left", fontsize=8.5, ncol=2, columnspacing=0.8, handlelength=1.6
    )
    ax = fig.add_subplot(g[1, 3:])
    panel(ax, "E   Matched profile in both comparison scans")
    for model, r, name, color in [
        ("chord", False, "Straight chord", BLUE),
        ("hermite", False, "Cubic Hermite", TEAL),
        ("chord", True, "Reversed time", MID),
    ]:
        q = profile[
            (profile.model == model)
            & (profile.test == "pooled")
            & (profile.reference_sigma == 6)
            & (profile.reversed == r)
        ]
        ax.plot(
            q.offset_hz,
            q.score,
            label=name,
            color=color,
            lw=1.7 if not r else 1.2,
            ls="--" if r else "-",
        )
    ax.axvline(0, color=RUST, ls="--", lw=1.3, ymax=0.865)
    ax.set_xlim(-500, 500)
    ax.set_xlabel("Common translation (Hz)")
    ax.set_ylabel("Pooled rank score")
    ax.margins(y=0.23)
    ax.legend(
        loc="upper left", fontsize=8.3, ncol=3, columnspacing=0.8, handlelength=1.6
    )
    q = wide[
        (wide.model == "chord")
        & (wide.reference_sigma == 6)
        & (~wide.reversed)
        & (wide.test == "pooled")
    ].iloc[0]
    fig.text(
        0.075,
        0.03,
        f"Panel D uses the straight chord and 22 Hz smoothing. Panel E at zero ranks {int(q['rank']):,} of {int(q['count']):,} shifts in the wider block. This comparison was retrospective.",
        color=MID,
        fontsize=9.4,
    )
    fig.savefig(ROOT / "nearby.png", dpi=165)
    plt.close(fig)


def distant():
    fixed = pd.read_csv(ROOT / "fixed.csv")
    training = pd.read_csv(ROOT / "training.csv")
    valid = training.merge(
        pd.read_csv(ROOT / "validation.csv"),
        on=["block", "model", "rank"],
        validate="one_to_one",
    )
    null = pd.read_csv(ROOT / "null_maxima.csv").maximum
    power = pd.read_csv(ROOT / "sensitivity.csv")
    bands = pd.read_csv(ROOT / "panels_train.csv").query("visit==1")
    fig = plt.figure(figsize=(12, 8.4))
    g = fig.add_gridspec(
        3,
        2,
        height_ratios=(0.43, 1, 1.0),
        left=0.078,
        right=0.966,
        top=0.834,
        bottom=0.110,
        wspace=0.24,
        hspace=0.60,
    )
    fig.text(
        0.074,
        0.946,
        "HIP 13402   /   Predicted relatives of a drifting radio line",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.075,
        0.901,
        "The original line is near 1188.54 MHz. The search used the same observations at 17 previously unopened frequency blocks.",
        color=MID,
        fontsize=10.5,
    )
    ax = fig.add_subplot(g[0, :])
    panel(ax, "A   Newly examined frequency blocks")
    for r in bands.itertuples():
        ax.axvspan(r.first_hz / 1.0e6, r.last_hz / 1.0e6, color=BLUE, alpha=0.87)
    ax.axvline(F[0] / 1.0e6, color=RUST, lw=1.6, ls="--")
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlim(1100, 1850)
    ax.spines["left"].set_visible(False)
    ax.annotate(
        "MLc1",
        xy=(F[0] * 1.0e-6, 0.5),
        xytext=(1102.0, 0.5),
        ha="left",
        va="center",
        color=RUST,
        weight="bold",
        arrowprops={"arrowstyle": "->", "lw": 1.4, "color": RUST},
    )
    ax.set_xlabel("Topocentric frequency (MHz)")
    ax = fig.add_subplot(g[1, 0])
    panel(ax, "B   Fixed forecasts")
    labels = ["digital", "spacing", "sideband", "harmonic", "known"]
    names = ["Electronic", "Clock", "Conjugate", "Ratio", "Known lines"]
    for i, kind in enumerate(labels):
        q = fixed[fixed.kind == kind]
        dx = np.linspace(-0.19, 0.19, len(q)) if len(q) > 1 else np.zeros(len(q))
        ax.scatter(
            i + dx,
            q.minimum,
            marker="o" if i != 4 else "D",
            s=24,
            c=BLUE if i != 4 else TEAL,
            zorder=3,
            alpha=0.8,
            edgecolors="white",
            linewidths=0.3,
        )
    ax.set_xticks(np.arange(len(labels)), names, fontsize=8.5)
    ax.set_ylabel("Weakest visit score")
    ax.axhline(3.0, ls="--", color=RUST, lw=1.3)
    ax.set_yscale("symlog", linthresh=3)
    ax.set_ylim(-3.3, 40)
    ax.set_yticks(
        [
            z
            for z in (-3, 0, 3, 10, 30, 100)
            if fixed.minimum.min() - 1.5 <= z <= fixed.minimum.max() * 1.4
        ],
        labels=[
            str(z)
            for z in (-3, 0, 3, 10, 30, 100)
            if fixed.minimum.min() - 1.5 <= z <= fixed.minimum.max() * 1.4
        ],
    )
    ax = fig.add_subplot(g[1, 1])
    panel(ax, "C   Locations selected using visits 1 and 2")
    lo = np.minimum(valid.z1, valid.z2)
    ax.scatter(lo, valid.z3, s=7, alpha=0.3, color=BLUE, edgecolors="none")
    ax.axhline(3, color=RUST, ls="--", lw=1.1)
    ax.axvline(3, color=RUST, ls="--", lw=1.1)
    ax.set_xlabel("Weaker training score")
    ax.set_ylabel("Third visit score")
    ax.set_yscale("symlog", linthresh=4)
    ax.set_xscale("symlog", linthresh=4)
    ax.set_xticks(
        [x for x in [2, 3, 4, 6, 10, 20, 40] if x <= lo.max() * 1.05],
        labels=[str(x) for x in [2, 3, 4, 6, 10, 20, 40] if x <= lo.max() * 1.05],
    )
    ax.set_yticks(
        [
            x
            for x in [-40, -20, -10, -4, 0, 3, 6, 10, 20, 40]
            if valid.z3.min() - 0.2 <= x <= valid.z3.max() + 0.5
        ],
        labels=[
            str(x)
            for x in [-40, -20, -10, -4, 0, 3, 6, 10, 20, 40]
            if valid.z3.min() - 0.2 <= x <= valid.z3.max() + 0.5
        ],
    )
    ax = fig.add_subplot(g[2, 0])
    panel(ax, "D   Best free-offset result across all blocks")
    ax.hist(
        null,
        bins=45,
        color="#b5ccdf",
        edgecolor="white",
        lw=0.45,
        label="Shifted visit 3",
    )
    ax.axvline(
        valid.minimum.max(),
        lw=2,
        color=RUST,
        label=f"Observed maximum {valid.minimum.max():.2f}",
    )
    ax.set_xlabel("Highest three-visit minimum")
    ax.set_ylabel("Number of controls")
    ax.legend(fontsize=8.6)
    ax = fig.add_subplot(g[2, 1])
    panel(ax, "E   Recovery of injected broad lines")
    for key, label, color, marker in [
        ("fixed", "Fixed forecast", TEAL, "o"),
        ("free", "Free offset", BLUE, "s"),
    ]:
        u = power[power.group == key]
        ax.plot(
            u.fraction * 100,
            u.recovery * 100,
            "-",
            marker=marker,
            color=color,
            lw=1.8,
            ms=5,
            label=label,
        )
    alternate = (
        pd.read_csv(ROOT / "block_sensitivity.csv").groupby("fraction").recovery.mean()
    )
    ax.plot(
        alternate.index * 100,
        alternate.to_numpy() * 100,
        marker="^",
        ms=5,
        color=RUST,
        ls="--",
        lw=1.5,
        label="Per-block control",
    )
    ax.set_ylim(-4, 105)
    ax.set_xlim(-4, 104)
    ax.set_xlabel("Injected peak relative to MLc1 (%)")
    ax.set_ylabel("Recovered (%)")
    ax.legend(
        loc="upper left",
        fontsize=8.5,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.86,
    )
    fig.text(
        0.078,
        0.024,
        "The dashed lines in B and C mark required scores. The dashed curve in E shows an additional calibration chosen after inspecting the data.",
        color=MID,
        fontsize=9.3,
    )
    fig.savefig(ROOT / "remote.png", dpi=165)
    plt.close(fig)


def drift_figure():
    from matplotlib.lines import Line2D

    from predict import DT, REL_TIME

    params = pd.read_csv(ROOT / "kinematics.csv").dropna(subset=["display"])
    views = pd.read_csv(ROOT / "waterfalls.csv")
    names = {
        "target": "MLc1 reference",
        "training": "Strongest training match",
        "validation": "Strongest three-visit match",
    }
    taglist = [tag for tag in names if tag in params.display.unique()]
    n = len(taglist)
    fig, axes = plt.subplots(n, 3, figsize=(12, 3 + 2.55 * n), squeeze=False)
    fig.subplots_adjust(
        left=0.077, right=0.968, top=0.81, bottom=0.105, wspace=0.115, hspace=0.57
    )
    fig.text(
        0.074,
        0.953,
        "HIP 13402   /   Do the best matches actually drift together?",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.074,
        0.916,
        "Darker pixels show greater standardized power. Each panel has its own contrast scale and predicted midpoint frequency.",
        color=MID,
        fontsize=10.4,
    )
    leg = [
        Line2D([0], [0], color=RUST, ls="--", lw=2, label="Forecast from MLc1"),
        Line2D([0], [0], color=BLUE, lw=2, label="Best local fit to each scan"),
    ]
    fig.legend(
        handles=leg,
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(0.063, 0.904),
        fontsize=10,
    )
    for i, tag in enumerate(taglist):
        subset = params[params.display == tag]
        for j in range(3):
            ax = axes[i, j]
            record = subset[subset.visit == j + 1].iloc[0]
            cut = views[(views.display == tag) & (views.visit == j + 1)].sort_values(
                "integration"
            )
            values = cut.filter(regex="^hz_").to_numpy()
            norm = np.quantile(values, [0.03, 0.98])
            ax.imshow(
                values,
                cmap="Greys",
                extent=(-603, 603, -8 * DT, 8 * DT),
                aspect="auto",
                origin="lower",
                vmin=norm[0],
                vmax=norm[1],
                interpolation="nearest",
            )
            for rate, delta, color, dash in [
                (record.free_rate, record.free_offset_hz, BLUE, "-"),
                (record.predicted_rate, 0, RUST, "--"),
            ]:
                ax.plot(
                    delta + rate * REL_TIME,
                    REL_TIME,
                    color="white",
                    lw=2.8,
                    ls=dash,
                    alpha=0.72,
                )
                ax.plot(delta + rate * REL_TIME, REL_TIME, color=color, ls=dash, lw=1.5)
            ax.set_xlim(-415, 415)
            ax.set_xticks([-400, -200, 0, 200, 400])
            ax.set_yticks([-100, 0, 100])
            if j:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel("Time offset (s)")
            if i == n - 1:
                ax.set_xlabel("Frequency offset (Hz)")
            ax.set_title(
                f"Visit {j + 1}     {record.predicted_rate:+.2f}  /  {record.free_rate:+.2f} Hz/s",
                loc="left",
                pad=5,
                fontsize=10,
            )
            ax.tick_params(labelsize=8.5)
            if j == 0:
                fr = subset.iloc[0].mid_hz / 1.0e6
                ax.text(
                    0,
                    1.235,
                    f"{chr(65 + i)}   {names[tag]}       {fr:.6f} MHz at the first midpoint",
                    fontsize=11.4,
                    weight="bold",
                    transform=ax.transAxes,
                )
    fig.text(
        0.075,
        0.023,
        "Rows are 17.99 s integrations smoothed only in frequency (10 Hz sigma). Blue fits are diagnostics and cannot revise the locked predictions.",
        color=MID,
        fontsize=9.4,
    )
    fig.savefig(ROOT / "drifts.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    style()
    nearby()
    distant()
    drift_figure()
