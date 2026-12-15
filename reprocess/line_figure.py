"""Plot the measured timing, profile and comparison dates for Mon-1144."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lines import FOCUS, ROOT, analyze, save
from measure import TICKS, get_sources, ticks
from spectral_times import MON

NAVY = "#172b42"
DIM = "#52647a"
OPT = "#3d5166"
BLUE = "#106ea7"
RED = "#c75524"
FOCUS_COLOR = "#932962"
SHADE = "#f4dcea"
GREY = "#a1b6c4"


def graph(profiles, frame, daily):
    dates = pd.read_csv(ROOT / "spectral_times.csv")
    exposure = dates[dates.focus].iloc[0]
    event = pd.read_csv(ROOT / "reserve_events.csv")
    t = ticks(event[(event.mon == MON) & (event.u >= 0.02)].hmjd.item())
    _, data = get_sources("reserve")
    src = data[MON]
    j = np.flatnonzero(src.t == t)[0]
    z = src.ot - t
    base = (
        np.median(src.opt[(z >= -68_000_000) & (z <= -36_000_000)])
        + np.median(src.opt[(z >= 36_000_000) & (z <= 68_000_000)])
    ) / 2
    dt = z / TICKS * 24
    opt = 100 * (src.opt / base - 1)
    ir = 100 * (src.ir / src.baseline[j] - 1)
    ix = (src.ir_times - t) / TICKS * 24
    start = 24 * (exposure.hstart - t / TICKS)
    end = 24 * (exposure.hend - t / TICKS)
    print("GIRAFFE time range vs. pair center, h", start, end)
    print(
        "Optical during exposure vs. local baseline, %",
        np.median(opt[(dt >= start) & (dt <= end)]),
    )
    print("IRAC profiles, delta h and percent by band")
    print(np.column_stack((ix, ir))[abs(ix[:, 0]) < 4])
    v = np.arange(-500, 501, 2)
    per_date = []
    for day in daily[daily.wing.notna()].utc_day:
        obs = np.stack(
            [np.interp(v, *profiles[k]) for k in frame[frame.utc_day == day].index]
        )
        per_date.append(np.median(obs, axis=0))
    daily_profile = np.stack(per_date)
    focus = daily[daily.wing.notna()].utc_day.to_numpy() == FOCUS
    center = daily_profile[focus][0]
    q16, q50, q84 = np.percentile(daily_profile[~focus], [16, 50, 84], axis=0)
    save(
        pd.DataFrame(
            {
                "velocity_kms": v,
                "during_dip": center,
                "others_q16": q16,
                "others_median": q50,
                "others_q84": q84,
            }
        ),
        "line_profile.csv",
    )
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
    fig, ax = plt.subplots(2, 2, figsize=(12.7, 8.35))
    fig.subplots_adjust(
        left=0.085, right=0.974, bottom=0.115, top=0.858, wspace=0.265, hspace=0.50
    )
    fig.text(
        0.052,
        0.95,
        "Mon-1144   /   Strong Hα wings during the optical dip",
        fontsize=20.8,
        weight="bold",
    )
    fig.text(
        0.052,
        0.91,
        "The spectrum preceded the infrared reference time by 2.32 hours. The summed wings ranked fourth over 18 usable dates.",
        fontsize=11.6,
        color=DIM,
    )
    for a in ax[0]:
        a.set_xlim(-10, 10)
        a.set_xticks(np.arange(-10, 11, 2))
        a.axvspan(start, end, color=SHADE, zorder=-2)
        a.axvline(0, color=GREY, ls="--", lw=1, zorder=-1)
        a.set_xlabel("Hours from paired midpoint")
        a.set_ylabel("Flux vs. local baseline (%)")
    a = ax[0, 0]
    a.scatter(dt, opt, s=11, c=OPT, linewidths=0)
    a.set_ylim(-28, 5)
    a.text(
        (start + end) / 2, 1.3, "GIRAFFE", color=FOCUS_COLOR, ha="center", fontsize=9.8
    )
    a.set_title("A   CoRoT optical flux", loc="left")
    a = ax[0, 1]
    a.scatter(
        ix[:, 0],
        ir[:, 0],
        s=39,
        c=BLUE,
        edgecolors="white",
        linewidths=0.5,
        label="IRAC 3.6 μm",
    )
    a.scatter(
        ix[:, 1],
        ir[:, 1],
        s=35,
        c=RED,
        marker="D",
        edgecolors="white",
        linewidths=0.5,
        label="IRAC 4.5 μm",
    )
    a.set_ylim(-2, 10)
    a.set_title("B   Infrared measurements on the same clock", loc="left")
    a.legend(frameon=False, loc="upper left", fontsize=9.5)
    a = ax[1, 0]
    a.set_title("C   Hα wings over 100–350 km/s", loc="left")
    a.axvspan(-100, 100, color="#edf1f4", zorder=-3)
    a.axhline(1, color=GREY, lw=0.8, ls="--")
    a.set_xlim(-425, 425)
    a.set_ylim(0, 20.5)
    for k, i in enumerate([(v >= 100) & (v <= 350), (v <= -100) & (v >= -350)]):
        a.fill_between(v[i], q16[i], q84[i], color="#dde8ef")
        a.plot(
            v[i],
            q50[i],
            c=BLUE,
            lw=1.6,
            label=None if k else "Other dates, median and 16–84% range",
        )
        a.plot(
            v[i], center[i], c=FOCUS_COLOR, lw=2.1, label=None if k else "During dip"
        )
    a.text(0, 6, "Core\nexcluded", color=DIM, fontsize=9.5, ha="center")
    a.legend(frameon=False, fontsize=9.25, loc="upper right", labelspacing=0.35)
    a.set_xlabel("Relative velocity (km/s)")
    a.set_ylabel("Flux / local continuum")
    a = ax[1, 1]
    a.set_title("D   The six dates with simultaneous optical data", loc="left")
    six = daily[daily.proxy.notna()]
    x = np.arange(len(six))
    col = [FOCUS_COLOR if d == FOCUS else BLUE for d in six.utc_day]
    a.bar(x, six.proxy, color=col, width=0.64)
    a.set_xticks(x, [f"{d}" for d in six.utc_day])
    a.set_xlabel("UTC day (MJD)")
    a.set_ylabel("Wings × relative optical flux (Å)")
    a.set_ylim(0, 46)
    for i, c, d in zip(x, col, six.proxy):
        a.text(i, d + 1, f"{d:.1f}", color=c, ha="center", fontsize=10)
    fig.text(
        0.085,
        0.028,
        "The shaded time span marks the 40-minute spectrum. The continuum-scaled line proxy depends on sky subtraction and stellar color.",
        fontsize=10.4,
        color=DIM,
    )
    fig.savefig(ROOT / "spectrum.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    graph(*analyze()[:3])
