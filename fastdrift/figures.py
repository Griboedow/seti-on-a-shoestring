"""Diagnostic figures from the tabulated measurements and real dynamic spectra."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicHermiteSpline
from scipy.ndimage import gaussian_filter1d

from copies import TRACKS, whiten
from fetch import ROOT, metadata, panel
from profiles import ORD, inputs, read

BLUE = "#146080"
RED = "#c04637"
INK = "#192e42"
GRAY = "#596979"
GOLD = "#be7a1a"
CROSS = pd.read_csv(ROOT.parent / "ridges" / "crosscheck.csv")
plt.rcParams.update(
    {
        "figure.facecolor": "#fdfdfc",
        "axes.facecolor": "#fdfdfc",
        "font.size": 10.2,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#84939b",
        "axes.grid": False,
        "figure.dpi": 125,
    }
)


def title(fig, t, sub):
    fig.text(0.074, 0.958, t, fontsize=19, weight="bold", color=INK, ha="left")
    fig.text(0.074, 0.918, sub, fontsize=11.2, color=GRAY, ha="left")


def mlc1():
    p = pd.read_csv(ROOT / "profiles.csv").query("candidate=='mlc1'")
    frames, _ = read()
    fig = plt.figure(figsize=(11.6, 7.2))
    gs = fig.add_gridspec(
        2,
        6,
        left=0.075,
        right=0.973,
        top=0.825,
        bottom=0.15,
        wspace=0.77,
        hspace=0.74,
        height_ratios=[1, 1.05],
    )
    title(
        fig,
        "MLc1   /   A broad signal with a changing drift",
        "HIP 13402   •   2 June 2016   •   16 integrations per visit   •   2.84 Hz per channel",
    )
    for j, q in enumerate(TRACKS.query("candidate=='mlc1'").itertuples()):
        ax = fig.add_subplot(gs[0, 2 * j : 2 * j + 2])
        z, _rate, _bins, _x, _y = inputs(q, frames[q.candidate][q.scan])
        loc = p.iloc[j]
        nu = loc.offset_hz + loc.slope * q.dt * ORD
        df = (np.arange(4096) - 2047) * q.hz
        smooth = gaussian_filter1d(z, 2.4, axis=1)
        pix = np.linspace(-170, 170, 210)
        fit = np.array([np.interp(pix + v, df, row) for v, row in zip(nu, smooth)])
        ax.imshow(
            fit,
            extent=(-170, 170, 16, 0),
            cmap="magma",
            aspect="auto",
            vmin=-0.55,
            vmax=1.6,
            interpolation="nearest",
        )
        ax.set_title(
            f"Visit {j + 1}     {loc.unswept_fwhm_hz:.0f} Hz wide", loc="left", pad=8
        )
        ax.set_yticks([0, 4, 8, 12, 16])
        if j == 0:
            ax.set_ylabel("Integration")
        else:
            ax.set_yticklabels([])
        ax.set_xlabel("Offset from fitted track (Hz)")
        for bound in [-0.5 * loc.unswept_fwhm_hz, 0.5 * loc.unswept_fwhm_hz]:
            ax.axvline(bound, color="white", lw=0.9, ls="--", alpha=0.7)
    a = fig.add_subplot(gs[1, :3])
    inj = pd.read_csv(ROOT / "conditional_injections.csv").query("truth=='unresolved'")
    for j, r in enumerate(p.itertuples()):
        arr = inj[inj.scan == r.scan].fwhm
        a.vlines(j, arr.min(), arr.max(), lw=8, color="#b8d5dc", zorder=2)
        a.scatter(j, np.median(arr), s=22, c=BLUE, zorder=3)
    a.scatter(
        np.arange(3), p.unswept_fwhm_hz, c=RED, s=54, zorder=4, label="Measured MLc1"
    )
    a.plot([], [], c="#b8d5dc", lw=6, label="Range of 256 narrow injections")
    a.set_xticks(np.arange(3), ["Visit 1", "Visit 2", "Visit 3"])
    a.set_xlim(-0.48, 2.5)
    a.set_ylim(0, 119)
    a.set_ylabel("Fitted width (Hz)")
    a.grid(axis="y", color="#dce4e7", lw=0.75)
    a.legend(frameon=False, fontsize=9, loc="center left", bbox_to_anchor=(0, 0.49))
    a.set_title("Motion alone leaves a much narrower line", loc="left", fontsize=11)
    b = fig.add_subplot(gs[1, 3:])
    m = pd.read_csv(ROOT / "motion.csv")
    v = m.intrinsic_drift_hz_s.to_numpy()
    times = (m.t - m.t.iloc[0]) / 60
    b.plot(
        times.iloc[[0, 2]],
        v[[0, 2]],
        color=GRAY,
        lw=1.4,
        ls="--",
        label="Endpoint interpolation",
    )
    b.errorbar(
        times,
        v,
        yerr=np.stack([m["slope_error_q0.975"], -m["slope_error_q0.025"]]),
        fmt="o",
        color=RED,
        ms=6.5,
        elinewidth=1.4,
        capsize=4,
        label="Drift after observer correction",
    )
    b.set_xticks([0, 6, 12, 18, 24])
    b.set_ylim(-1.51, -0.58)
    b.grid(axis="y", color="#dce4e7", lw=0.75)
    b.set_xlabel("Minutes since first visit midpoint")
    b.set_ylabel("Drift (Hz/s)")
    b.set_title(
        "The middle drift lies above the endpoint chord", loc="left", fontsize=11
    )
    b.annotate(
        "+0.405 Hz/s",
        xy=(times.iloc[1], -1.11),
        xytext=(14, -0.94),
        textcoords="data",
        color=INK,
        fontsize=10,
        arrowprops={"arrowstyle": "->", "color": GRAY},
    )
    fig.text(
        0.075,
        0.035,
        "Top panels show the measured power after shifting each row and smoothing in frequency. Dashed lines mark the fitted FWHM.\nThe drift bars use the central 95% of conditional injection errors. These diagnostics apply to an already selected signal.",
        color=GRAY,
        fontsize=9.4,
    )
    fig.savefig(ROOT / "mlc1.png", dpi=165)
    plt.close(fig)


def mlc2():
    d = CROSS[CROSS.candidate == "mlc2"]
    v = (
        pd.read_csv(ROOT / "clock_census.csv")
        .set_index("scan")
        .loc[d.other_scan.to_numpy()]
    )
    curve = CubicHermiteSpline(d.start_seconds.to_numpy(), v.step, v.step_rate)
    tiles = {k: [] for k in [48749, 48750, 48751]}
    for rec in metadata():
        if rec["candidate"] != "mlc2":
            continue
        row = d[d.scan == rec["scan"]].iloc[0]
        ticks = curve(row.start_seconds + (np.arange(16) + 0.5) * row.tsamp)
        f, p, _h = panel(rec)
        z = whiten(p)
        for k, r in tiles.items():
            dl = np.linspace(-42, 42, 120)
            u = np.array([np.interp(t * k + dl, f, a) for t, a in zip(ticks, z)])
            r.append(u)
    fig = plt.figure(figsize=(11.6, 7.2))
    gs = fig.add_gridspec(
        2,
        6,
        left=0.075,
        right=0.973,
        top=0.828,
        bottom=0.153,
        wspace=0.77,
        hspace=0.74,
        height_ratios=[1.11, 1],
    )
    title(
        fig,
        "MLc2   /   The candidate is one side of a triplet",
        "HIP 118212   •   30 December 2016   •   Predicted from 13–17 distant harmonics in each scan",
    )
    for j, (k, r) in enumerate(tiles.items()):
        ax = fig.add_subplot(gs[0, 2 * j : 2 * j + 2])
        ax.imshow(
            np.arcsinh(np.concatenate(r)),
            extent=(-42, 42, 48, 0),
            cmap="magma",
            aspect="auto",
            vmin=-1.1,
            vmax=2.7,
            interpolation="nearest",
        )
        ax.set_title(
            ["Predicted lower sideband", "Central carrier", "MLc2, upper sideband"][j],
            loc="left",
            fontsize=11.5,
            pad=8,
        )
        ax.set_yticks(
            [8, 24, 40], ["Visit 1", "Visit 2", "Visit 3"] if j == 0 else ["", "", ""]
        )
        for bound in [16, 32]:
            ax.axhline(bound, color="#eeeeee", lw=1.15)
        ax.set_xlabel(f"Offset from order {k:,} (Hz)")
    a = fig.add_subplot(gs[1, :3])
    s = pd.read_csv(ROOT / "sidebands.csv")
    for idx, group in s.groupby("scan"):
        a.plot(
            group.offset_order,
            group.score,
            "o",
            ms=4,
            color=[BLUE, RED, GOLD][idx // 2],
            alpha=0.85,
            label=f"Visit {idx // 2 + 1}",
        )
    a.set_title("Power at 51 predicted frequencies", loc="left", fontsize=11)
    a.set_ylabel("Track score")
    a.set_xlabel("Order relative to the carrier")
    a.axvline(0, color=GRAY, lw=0.8, ls="--", zorder=-1)
    a.set_yscale("symlog", linthresh=4)
    a.set_yticks([-3, 0, 3, 10, 30, 75], ["−3", "0", "3", "10", "30", "75"])
    a.set_ylim(-4.2, 110)
    a.grid(axis="y", color="#dce4e7", lw=0.75)
    a.legend(loc="upper left", frameon=False, fontsize=9)
    b = fig.add_subplot(gs[1, 3:])
    r = pd.read_csv(ROOT / "forecast.csv").query("model=='linear'")
    colors = [BLUE if i % 2 == 0 else GOLD for i in r.scan]
    b.bar(r.scan, r.score, color=colors, width=0.65)
    b.set_xticks(r.scan, ["ON 1", "OFF 1", "ON 2", "OFF 2", "ON 3", "OFF 3"])
    b.set_title("Predicted MLc2 track in all six pointings", loc="left", fontsize=11)
    b.set_ylabel("Track score")
    b.set_ylim(0, 42)
    for x, y in zip(r.scan, r.score):
        b.text(x, y + 1.4, f"{y:.1f}", ha="center", fontsize=9.5, color=INK)
    b.set_xlabel("Pointing in chronological order")
    fig.text(
        0.075,
        0.033,
        "All three images use the same power scale and time sequence, with frequency set by the other harmonics. The spacing is about 27,648 Hz.\nScores compare the predicted track with nearby translations. The OFF pointings are toward different stars.",
        color=GRAY,
        fontsize=9.4,
    )
    fig.savefig(ROOT / "mlc2.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    mlc1()
    mlc2()
