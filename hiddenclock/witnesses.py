"""Reconstruct the two explicitly predicted clock trains in one simulation."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from clock_search import HERE, SCRATCH, DT
from correct import scheduled


def predicted(cycle, p, epoch, phase):
    t = epoch + p*cycle
    return t + (792/86400)*np.sin(2*np.pi*t/730.5+phase)


def main():
    df = pd.read_csv(HERE/"ambiguity_trials.csv.gz")
    d = df[(df.window == "early") & (df["case"] == "two_years") &
           (df.kepid == 5972334) & (df.seed == 3020)].iloc[0]
    fig, axs = plt.subplots(2, 1, figsize=(10, 5.5), height_ratios=[1, 1.15])
    for j, stage in enumerate(["early", "late"]):
        data = np.load(SCRATCH/f"5972334_{stage}.npy")
        data[:, -1] = 0.
        events, _, _, n = scheduled(data, d.period, d.offset, .3, 0.,
                                    [83, 5972334, 3020, j], (730.5, 792., d.phase))
        t = events[:, 0]-100
        k = np.rint((t-d.offset)/d.period)
        ref = d.offset+k*d.period
        grid = np.arange(k.min(), k.max()+1.)
        t0 = d.offset+grid*d.period
        ax = axs[j]
        ax.errorbar(ref, (t-ref)*1440, yerr=DT*720, fmt="none", ecolor="#8694a7",
                    capsize=2, alpha=.92, label="Exposure")
        for prefix, color in [("low", "#006e75"), ("high", "#b74719")]:
            p, e, f = d[prefix], d[prefix+"_epoch"], d[prefix+"_phase"]
            hits = abs(predicted(k, p, e, f)-t) <= DT/2+1.e-9
            assert j or hits.all()
            print(stage, prefix, p, hits.sum(), n)
            ax.plot(t0, (predicted(grid, p, e, f)-t0)*1440, color=color,
                    lw=2, label=f"{p:.6f} d")
        ax.plot(t0, (predicted(grid, d.period, d.offset, d.phase)-t0)*1440,
                color="#223450", ls="--", label="Injected")
        ax.set_title(["Both clocks fit all 45 early pulses",
                      "The clocks separate on later exposures"][j], loc="left", fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylabel("Delay (min)")
        ax.grid(axis="y", alpha=.15)
        ax.margins(x=.025)
        if not j:
            handles, labels = ax.get_legend_handles_labels()
    axs[-1].set_xlabel("Days from BKJD 100, measured on the injected clock before orbital delay")
    fig.legend(handles, labels, frameon=False, loc="upper center", ncol=4)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(HERE/"ambiguity.png", dpi=155)


if __name__ == "__main__":
    main()
