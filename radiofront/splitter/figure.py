"""Plot the changing spectral delay in all measured times, without fitting it to I."""

import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from inputs import HERE
from motion import DURATION, Observation, read

ink = "#132e49"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#bed0db",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9,
    }
)


def render():
    fit = np.array(json.loads((HERE / "trajectory.json").read_text()))
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 5.8), sharex=True)
    fig.subplots_adjust(
        left=0.085, right=0.97, bottom=0.17, top=0.82, hspace=0.22, wspace=0.12
    )
    delays = np.linspace(38, 50, 241)
    rows = []
    for i, band in enumerate(("UHF", "S")):
        y = read(band, "VI")
        for j, key in enumerate("VI"):
            s = Observation(band, y[:, :, j])
            ax = axes[i, j]
            span = DURATION[band] / 2
            amplitude = abs(s.y @ np.exp(-2j * np.pi * s.freq[:, None] * delays)) / len(
                s.freq
            )
            clipped = np.percentile(amplitude, 99)
            ax.imshow(
                amplitude.T,
                cmap="magma",
                origin="lower",
                extent=[-span, span, 37.975, 50.025],
                interpolation="nearest",
                vmin=0,
                vmax=clipped,
                aspect="auto",
            )
            t = np.linspace(-span, span, 240)
            predict = fit[0] + fit[1] * (t / 1000) + fit[2] * (t / 1000) ** 2
            ax.plot(t, predict, lw=2.2, ls="--", color=ink, alpha=0.72)
            ax.plot(t, predict, lw=1.25, ls="--", color="#e0ffff")
            for pos in [-span / 2, span / 2]:
                ax.axvline(pos, color="white", lw=0.8, alpha=0.7)
            ax.set_yticks([40, 42, 44, 46, 48])
            ax.set_xticks([-800, -400, 0, 400, 800])
            ax.set_ylim(38, 50)
            if j == 0:
                ax.set_ylabel(("UHF" if i == 0 else "S band") + "   ·   Delay (ns)")
            else:
                ax.tick_params(labelleft=False)
            ax.text(
                0.025,
                0.9,
                f"{key}  ·  99th percentile {clipped:.3f}",
                transform=ax.transAxes,
                color="white",
                size=8,
                va="center",
                bbox={
                    "boxstyle": "round,pad=.22",
                    "facecolor": ink,
                    "edgecolor": "none",
                    "alpha": 0.72,
                },
            )
            idx = (delays >= 40) & (delays <= 47)
            for x, row in zip(s.time, amplitude, strict=True):
                rows.append(
                    [
                        band,
                        key,
                        x * 1000,
                        delays[idx][np.argmax(row[idx])],
                        np.max(row[idx]),
                    ]
                )
    fig.text(
        0.085,
        0.919,
        "A changing delay away from the main pulse",
        size=14,
        fontweight="bold",
    )
    fig.text(
        0.085,
        0.856,
        "Circular polarization V used to fit the path",
        size=10,
        fontweight="bold",
    )
    fig.text(
        0.555, 0.856, "Total intensity I at the same path", size=10, fontweight="bold"
    )
    fig.text(0.52, 0.095, "Time from the middle of each recording (s)", ha="center")
    fig.text(
        0.52,
        0.035,
        "The dashed curve uses only V outside the vertical lines. Lighter pixels indicate stronger ripples in each panel.",
        ha="center",
    )
    fig.savefig(HERE / "background.png", dpi=150)
    pd.DataFrame(
        rows, columns=["band", "stokes", "seconds", "peak_delay_ns", "amplitude"]
    ).to_csv(HERE / "display.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    render()
