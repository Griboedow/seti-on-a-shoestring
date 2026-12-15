"""Summarize the locked results. Make a diagnostic figure and verify event arithmetic."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from measure import HALVES, ROOT, TICKS, get_sources, save, stars, ticks

NAVY = "#172b42"
DIM = "#52647a"
OPT = "#3d5166"
BLUE = "#106ea7"
RED = "#c75524"
EARLY = "#2b6f93"
LATE = "#d28432"
INK = "#244233"


def read_stage(half, tbl):
    e = pd.read_csv(ROOT / f"{half}_events.csv").merge(
        tbl[["role", "lctype_corot"]], on="mon"
    )
    s = pd.read_csv(ROOT / f"{half}.csv")
    inj = pd.read_csv(ROOT / f"{half}_injections.csv").merge(tbl[["role"]], on="mon")
    return (
        e[e.role == "dipper"].copy(),
        s[s.role == "dipper"].copy(),
        inj[inj.role == "dipper"].copy(),
    )


def audit(half, events, summary):
    # Recalculate event contrasts with direct masks, including field references.
    tbl, sources = get_sources(half)
    for e in events.itertuples():
        s = sources[e.mon]
        t = ticks(e.hmjd)
        z = s.ot - t
        left = (z >= -68_000_000) & (z <= -36_000_000)
        right = (z >= 36_000_000) & (z <= 68_000_000)
        base = (np.median(s.opt[left]) + np.median(s.opt[right])) / 2
        core = np.median(s.opt[np.abs(z) <= 3_500_000])
        assert abs(1 - core / base - e.depth) < 1e-10

        def direct(x, ct):
            offset = x.ir_times.sum(axis=1) // 2 - ct
            l = np.median(
                x.ir[(offset >= -68_000_000) & (offset <= -36_000_000)], axis=0
            )
            r = np.median(x.ir[(offset >= 36_000_000) & (offset <= 68_000_000)], axis=0)
            m = np.median(x.ir[np.abs(offset) <= 7_500_000], axis=0)
            return m / ((l + r) / 2) - 1

        raw = direct(s, t)
        np.testing.assert_allclose(raw, [e.raw36, e.raw45], rtol=0, atol=1.0e-10)
        ref = []
        for m in tbl[tbl.lctype_corot == "N"].index:
            other = sources[m]
            near = min(other.t, key=lambda v: abs(v - t))
            if abs(near - t) <= TICKS / 32:
                ref.append(direct(other, near))
        assert len(ref) == e.n_ref
        cal = (1 + raw) / (1 + np.median(ref, axis=0)) - 1
        np.testing.assert_allclose(cal, [e.cal36, e.cal45], rtol=0, atol=1.0e-10)
        assert abs(min(*raw, *cal) - e.u) < 1e-10
    for name, g in events.groupby("mon"):
        assert (np.diff(np.sort(g.hmjd)) > 1.36).all()
        st = summary[summary.mon == name].iloc[0]
        if len(g) >= 2:
            assert abs(g.u.median() - st.score) < 1.0e-10
    print(f"{half} direct event audit passed, {len(events)} dips")
    return sources


def count_positives(e):
    return int(((e.raw36 > 0) & (e.raw45 > 0)).sum())


def summarize(stage):
    entries = []
    for h, (e, s, inj) in stage.items():
        d = {
            "half": h,
            "dippers": len(s),
            "one_or_more": e.mon.nunique(),
            "repeated": int((s.n_events >= 2).sum()),
            "events": len(e),
            "raw_both_fainter": int(((e.raw36 < 0) & (e.raw45 < 0)).sum()),
            "raw_both_brighter": count_positives(e),
            "cal_both_fainter": int(((e.cal36 < 0) & (e.cal45 < 0)).sum()),
            "cal_both_brighter": int(((e.cal36 > 0) & (e.cal45 > 0)).sum()),
            "pass_events": int((e.u >= 0.02).sum()),
            "pass_stars": int(s.gate.sum()),
            "med_depth": e.depth.median(),
            "med_cal36": e.cal36.median(),
            "med_cal45": e.cal45.median(),
            "med_abs_ref36": e.ref36.abs().median(),
            "med_abs_ref45": e.ref45.abs().median(),
        }
        entries.append(d)
    totals = pd.DataFrame(entries)
    a = stage["early"][2].merge(
        stage["reserve"][2],
        on=["mon", "amplitude", "role"],
        suffixes=("_early", "_reserve"),
    )
    recovered = []
    for amp, b in a.groupby("amplitude"):
        can1 = b.n_events_early >= 2
        can2 = b.n_events_reserve >= 2
        passed = b.gate_early & b.rank_gate_reserve
        best = (
            b[b.gate_early]
            .sort_values(["score_early", "mon"], ascending=[False, True])
            .head(1)
        )
        recovered.append(
            {
                "amplitude": amp,
                "early_available": int(can1.sum()),
                "early_gate": int(b.gate_early.sum()),
                "reserve_available": int(can2.sum()),
                "reserve_gate": int(b.gate_reserve.sum()),
                "reserve_with_rank": int(b.rank_gate_reserve.sum()),
                "both_available": int((can1 & can2).sum()),
                "complete": int(passed.sum()),
                "all_injected_nominee": "none" if best.empty else best.mon.item(),
                "all_injected_pass": bool(len(best) and best.rank_gate_reserve.item()),
            }
        )
    recovery = pd.DataFrame(recovered)
    print(totals.to_string(index=False))
    print(recovery.to_string(index=False))
    print("Both halves with two or more events")
    print(a[(a.n_events_early >= 2) & (a.n_events_reserve >= 2)].mon.unique())
    print("Injected passes")
    print(a[a.gate_early & a.rank_gate_reserve].to_string(index=False))
    save(totals, "counts.csv")
    save(recovery, "sensitivity.csv")
    return recovery


def draw_curve(ax, src, e, panel, half):
    t = ticks(e.hmjd)
    z = src.ot - t
    base = (
        np.median(src.opt[(z >= -68_000_000) & (z <= -36_000_000)])
        + np.median(src.opt[(z >= 36_000_000) & (z <= 68_000_000)])
    ) / 2
    x = z * 24 / TICKS
    y = 100 * (src.opt / base - 1)
    k = np.flatnonzero(src.t == t)[0]
    tx = (src.ir_times - t) * 24 / TICKS
    ir = 100 * (src.ir / src.baseline[k] - 1)
    ax.axhline(0, color="#94a1ae", lw=1, zorder=0)
    for j in (-1, 1):
        ax.axvspan(j * 0.36 * 24, j * 0.68 * 24, color="#e7eef4", zorder=-1)
    ax.axvspan(-1.8, 1.8, color="#fff0d6", zorder=-1)
    ax.scatter(x, y, s=7, c=OPT, alpha=0.84, linewidths=0)
    ax.scatter(
        tx[:, 0], ir[:, 0], s=28, c=BLUE, edgecolors="white", linewidths=0.5, zorder=4
    )
    ax.scatter(
        tx[:, 1],
        ir[:, 1],
        s=27,
        c=RED,
        marker="D",
        edgecolors="white",
        linewidths=0.5,
        zorder=5,
    )
    ax.set_xlim(-18, 18)
    ax.set_xticks(np.arange(-18, 19, 6))
    lo, hi = np.min(y[abs(x) <= 18]), np.max(y[abs(x) <= 18])
    ax.set_ylim(min(-11.0, lo - 1.6), max(11.0, hi + 1.6))
    ax.set_xlabel("Hours from paired midpoint")
    ax.set_ylabel("Flux vs. local baseline (%)")
    star = int(e.mon.split("-")[-1])
    ax.set_title(
        f"{panel}   Mon-{star}   /   {half}   /   HMJD {e.hmjd:.5f}", loc="left"
    )


def figure(stage, sources, recovery):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.2,
            "text.color": NAVY,
            "axes.labelcolor": NAVY,
            "axes.titlesize": 11.9,
            "axes.titleweight": "bold",
            "axes.titlepad": 10,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#b3c2cd",
            "xtick.color": DIM,
            "ytick.color": DIM,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(12.7, 8.7))
    fig.subplots_adjust(
        left=0.085, right=0.974, bottom=0.092, top=0.819, wspace=0.265, hspace=0.49
    )
    fig.text(
        0.052,
        0.95,
        "Two infrared rises above 2% in 56 optical dips",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.052,
        0.914,
        "Each occurred once on a different star. Neither star passed the recurrence rule.",
        fontsize=12,
        color=DIM,
    )
    for j, (half, (e, _, _)) in enumerate(stage.items()):
        selected = e[e.u >= 0.02].iloc[0]
        draw_curve(axes[0, j], sources[half][selected.mon], selected, "AB"[j], half)
    legend = [
        Line2D([], [], ls="", color=c, marker=m, markersize=z, label=l)
        for c, m, z, l in [
            (OPT, "o", 4, "CoRoT"),
            (BLUE, "o", 6, "IRAC 3.6 μm"),
            (RED, "D", 5, "IRAC 4.5 μm"),
        ]
    ]
    fig.legend(
        handles=legend,
        loc="center left",
        bbox_to_anchor=(0.045, 0.877),
        ncol=3,
        frameon=False,
        handletextpad=0.3,
        columnspacing=1.3,
    )
    fig.text(
        0.486,
        0.871,
        "Colored points show raw pairs. Blue shading marks the baseline, gold the core.",
        fontsize=9.9,
        color=DIM,
    )
    ax = axes[1, 0]
    ax.axvspan(2, 10, ymin=16 / 24, ymax=1, color="#e8f4e9", zorder=-1)
    ax.axhline(0, color="#9baab3", lw=0.8)
    ax.axvline(0, color="#9baab3", lw=0.8)
    ax.axhline(2, color=INK, lw=0.8, ls="--")
    ax.axvline(2, color=INK, lw=0.8, ls="--")
    for color, mark, (h, (e, _, _)) in zip([EARLY, LATE], ["o", "^"], stage.items()):
        ax.scatter(
            100 * e.cal36,
            100 * e.cal45,
            s=36,
            edgecolors="white",
            linewidths=0.55,
            c=color,
            marker=mark,
            label=f"{h.capitalize()} ({len(e)})",
        )
        for r in e[e.u >= 0.02].itertuples():
            ax.annotate(
                "Mon-" + str(int(r.mon.split("-")[-1])),
                (100 * r.cal36, 100 * r.cal45),
                xytext=(-8, 1),
                textcoords="offset points",
                ha="right",
                color=INK,
                fontsize=9,
            )
    ax.set_xlim(-19, 10)
    ax.set_ylim(-14, 10)
    ax.set_xlabel("3.6 μm change (%)")
    ax.set_ylabel("4.5 μm change (%)")
    ax.legend(loc="upper left", frameon=False, fontsize=9.5)
    ax.set_title("C   All dips after field correction", loc="left")
    ax = axes[1, 1]
    ix = np.arange(len(recovery))
    for j, (name, den, color, label) in enumerate(
        [
            ("early_gate", 5, EARLY, "Early"),
            ("reserve_with_rank", 9, LATE, "Reserve"),
            ("complete", 4, INK, "Both"),
        ]
    ):
        y = 100 * recovery[name] / den
        xx = ix + (j - 1) * 0.255
        ax.bar(xx, y, width=0.23, color=color, label=f"{label} (n = {den})")
        for pos, n, yy in zip(xx, recovery[name], y):
            ax.text(pos, yy + 1.6, str(int(n)), fontsize=9, ha="center", color=color)
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylim(0, 83)
    ax.set_xticks(ix, [f"{100 * k:.0f}%" for k in recovery.amplitude])
    ax.set_ylabel("Recovered stars (%)")
    ax.set_xlabel("Added Gaussian peak in each infrared band")
    ax.set_title("D   Recovery when optical events repeat", loc="left")
    ax.legend(loc="upper left", frameon=False, fontsize=9.4)
    fig.text(
        0.085,
        0.021,
        "CSI 2264   /   Bars show recovery among stars with ≥2 events. Labels count recoveries. Reserve recovery includes the shift-rank test.",
        fontsize=10,
        color=DIM,
    )
    fig.savefig(ROOT / "response.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    stages = {h: read_stage(h, stars()) for h in HALVES}
    sources = {h: audit(h, e, s) for h, (e, s, _) in stages.items()}
    recovery = summarize(stages)
    figure(stages, sources, recovery)
