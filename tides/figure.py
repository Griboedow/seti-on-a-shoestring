"""Diagnostic figure from archived coefficient tables and model bounds."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from retrieve import ROOT

INK = "#142F40"
TEAL = "#00776D"
OCHRE = "#B64D18"
BLUE = "#245DA0"
MUTED = "#50647B"
LIGHT = "#D9E3EB"
COLORS = [OCHRE, TEAL, BLUE]
plt.rcParams.update(
    {
        "font.size": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": MUTED,
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
    }
)


def main():
    fig, axes = plt.subplots(
        2, 2, figsize=(12.7, 9.1), gridspec_kw={"hspace": 0.50, "wspace": 0.32}
    )
    fig.subplots_adjust(left=0.095, right=0.975, bottom=0.092, top=0.89)
    fig.text(
        0.05,
        0.955,
        "LHS 1817   /   How much can the stellar surfaces explain?",
        fontweight="bold",
        fontsize=17,
    )
    for ax in axes.flat:
        ax.grid(color=LIGHT, linewidth=0.7)
        ax.set_axisbelow(True)

    a, b, c, d = axes.flat
    DATA = pd.read_csv(ROOT / "models_orbit.csv")
    model = DATA.query("case=='adopted' and band=='TESS'").iloc[0]
    seas = pd.read_csv(ROOT / "seasons.csv").query(
        "variant=='standard' and season!='mean'"
    )
    a.set_title("A    The optical third harmonic changes sign", loc="left", pad=12)
    a.axhline(0, color=MUTED, lw=0.8)
    a.axvline(0, color=MUTED, lw=0.8)
    a.scatter(model.C3, model.S3, c=INK, s=100, marker="*", zorder=4)
    a.annotate(
        "Forecast",
        (model.C3, model.S3),
        xytext=(-26, -21),
        textcoords="offset points",
        weight="bold",
    )
    for (_, s), color, xy in zip(
        seas.iterrows(), COLORS, [(-103, 13), (-44, 60), (-1, 46)], strict=True
    ):
        a.errorbar(
            s.C3,
            s.S3,
            xerr=[[s.C3 - s.C3_lo], [s.C3_hi - s.C3]],
            yerr=[[s.S3 - s.S3_lo], [s.S3_hi - s.S3]],
            marker="o",
            ms=7,
            color=color,
            lw=1.6,
            capsize=3,
        )
        a.annotate(
            "S" + s.season,
            (s.C3, s.S3),
            xytext=xy,
            textcoords="offset points",
            weight="bold",
            color=color,
        )
    a.set(
        xlim=(-333, 174),
        ylim=(-370, 205),
        xlabel="C3 in TESS (ppm)",
        ylabel="S3 in TESS (ppm)",
    )
    b.set_title("B    Radius if all of C2 comes from tides", loc="left", pad=12)
    r = pd.read_csv(ROOT / "radius.csv").query("case=='nominal'")
    b.axvspan(0.28, 0.30, color=LIGHT, alpha=0.8)
    b.text(0.29, 3.54, "Prior", ha="center", color=MUTED, weight="bold")
    for j, item in enumerate(r.iloc[:3].itertuples()):
        b.scatter(item.radius_from_C2, 3 - j, c=COLORS[j], s=56, zorder=3)
        b.text(
            item.radius_from_C2 + 0.0021,
            3 - j,
            f"{item.radius_from_C2:.3f}",
            va="center",
            color=COLORS[j],
            weight="bold",
        )
    q = r.iloc[-1]
    b.errorbar(
        q.R_from_vsini,
        0,
        xerr=q.R_from_vsini_err,
        color=INK,
        marker="D",
        ms=6,
        capsize=3,
        lw=2,
    )
    b.set(
        ylim=(-0.49, 3.94),
        xlim=(0.272, 0.355),
        yticks=[0, 1, 2, 3],
        yticklabels=["Line width", "S73", "S59+60", "S19+20"],
        xlabel="M-star radius (solar radii)",
    )
    b.set_xticks(np.arange(0.28, 0.351, 0.01))
    c.set_title("C    The predicted W2 signal stays small", loc="left", pad=12)
    cryo = pd.read_csv(ROOT / "cryo.csv").query("source=='LHS1817' and terms==1")
    for j, z in enumerate(cryo.itertuples()):
        c.plot(
            [z.model_amp1 / 1.0e4, z.amp1 / 1.0e4], [1 - j, 1 - j], lw=2, color=LIGHT
        )
        c.scatter(
            z.model_amp1 / 1.0e4,
            1 - j,
            color=TEAL,
            s=65,
            marker="D",
            zorder=5,
            label="Model on scan times" if j == 0 else None,
        )
        c.scatter(
            z.amp1 / 1.0e4,
            1 - j,
            color=OCHRE,
            s=74,
            zorder=5,
            label="WISE observation" if j == 0 else None,
        )
        for val, color in [(z.model_amp1, TEAL), (z.amp1, OCHRE)]:
            c.text(
                val / 1.0e4,
                1 - j + 0.13,
                f"{val / 1.0e4:.3f}%" if val < 1000 else f"{val / 1.0e4:.2f}%",
                color=color,
                ha="center",
                weight="bold",
            )
    c.set_xscale("log")
    c.set(
        xlim=(0.016, 11.0),
        ylim=(-0.67, 1.56),
        yticks=[1, 0],
        yticklabels=["March", "Sept."],
        xlabel="4.6 µm first harmonic semiamplitude (%)",
    )
    c.set_xticks(
        [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10],
        labels=["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10"],
    )
    c.minorticks_off()
    c.legend(
        frameon=False,
        loc="lower center",
        ncol=2,
        fontsize=9.5,
        handletextpad=0.3,
        columnspacing=1.1,
    )

    d.set_title("D    March colour exceeds the spot prediction", loc="left", pad=12)
    limits = pd.read_csv(ROOT / "limits.csv")
    cloud = pd.read_csv(ROOT / "paired_draws.csv.gz") * 100
    v = pd.read_csv(ROOT / "paired.csv").C1.to_numpy() * 100
    d.scatter(cloud.C1_W2, cloud.C1_W3, color=BLUE, s=5, alpha=0.055, lw=0)
    d.scatter(v[0], v[1], s=72, c=OCHRE, edgecolors="white", lw=0.8, zorder=5)
    d.annotate(
        "12 scans",
        (v[0], v[1]),
        xytext=(-87, 9),
        textcoords="offset points",
        weight="bold",
        color=OCHRE,
        arrowprops={"arrowstyle": "-", "color": OCHRE},
    )
    for name, color, style in [("full", TEAL, "-"), ("wide_combined", MUTED, "--")]:
        z = limits[limits.case == name].sort_values("cap_W2")
        d.plot(z.cap_W2 * 100, z.max_W3 * 100, color=color, lw=2.2, ls=style)
    d.text(
        1.34,
        2.95,
        "Nominal limit",
        color=TEAL,
        rotation=16,
        rotation_mode="anchor",
        fontsize=10,
        weight="bold",
    )
    d.text(
        1.28,
        5.90,
        "Extreme limit",
        color=MUTED,
        rotation=16,
        rotation_mode="anchor",
        fontsize=10,
        weight="bold",
    )
    d.set(
        xlim=(1, 10.5),
        ylim=(0, 16.3),
        xlabel="4.6 µm signed C1 (%)",
        ylabel="12 µm signed C1 (%)",
    )
    fig.text(
        0.05,
        0.019,
        "A   Bars span the central 95% of block and orbit resamples.      B   The shaded range is the published radius ± 0.01.      D   Blue points resample paired scans and the clock.",
        fontsize=9,
        color=MUTED,
    )
    fig.savefig(ROOT / "tides.png", dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    main()
