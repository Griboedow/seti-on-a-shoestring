"""Plot the strongest TESS pair at the prescribed time, including the PSF diagnostic."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tess import CACHE, ROOT, ZERO, catalog, design, fit, load_series, randomization


def main():
    nodes, _, nights, times, swap = design()
    targets = pd.read_csv(ROOT / "nominations.csv").query("rank == 1")
    pair = targets.pair.iloc[0]
    ground = pd.read_csv(ROOT / "ground.csv").set_index("node")
    extra = pd.read_csv(ROOT / "secondary.csv").set_index("node")
    files = {(r.TICID, r.sector): f for r, f, _ in catalog()}
    with np.load(CACHE / "screen.npz") as data:
        keep = data["valid"]
        scores = data["scores"][keep]
    peak = scores[:, ZERO].max()
    maxima, rank = randomization(scores, nights[keep])
    assert np.isclose(peak, targets.pair_score.iloc[0])

    ink, blue, rust = "#162c3f", "#17658a", "#b74723"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": "#a9b5b9",
                         "axes.spines.right": False, "axes.spines.top": False})
    fig = plt.figure(figsize=(11, 5.2))
    grid = fig.add_gridspec(2, 2, width_ratios=(1.34, 1), left=.079, right=.97,
                            top=.77, bottom=.16, hspace=.31, wspace=.23)
    fig.text(.055, .917, "The strongest TESS pair scored near the control median",
             fontsize=17, weight="bold")
    fig.text(.055, .855, f"Palomar saw these stars {abs(swap[pair, 0]):.0f} seconds apart. "
             "The blue band marks the same three minutes after correcting the light travel time.",
             fontsize=10.4)
    for i, t in enumerate(targets.itertuples()):
        ax = fig.add_subplot(grid[i, 0])
        lc = load_series(files[t.TICID, t.sector])
        _, baseline = fit(lc, times[[pair]])
        dt = (lc.time-times[pair])/60
        inside = abs(dt) < 14
        x, y = dt[inside], (lc.counts[inside, 0]/baseline[0, 0] - 1) * 100
        ax.axvspan(-1.5, 1.5, color="#ddf0f7", lw=0)
        ax.axhline(0, color="#a9b5b9", lw=.9)
        ax.hlines(y, x-1, x+1, lw=2, color=blue)
        ax.scatter(x, y, color=blue, s=22, zorder=3)
        psf = ground.loc[t.node].status != "covered"
        g = (extra if psf else ground).loc[t.node]
        assert g.status == "covered"
        tx = ((nodes.loc[t.node].btjd-2800)*86400 - times[pair])/60
        ax.errorbar(tx, 100*g.corrected, yerr=100*g.sigma, xerr=.25, fmt="D", color=rust,
                    lw=1.6, ms=5, zorder=5, capsize=3)
        ax.text(.015, .83, f"TIC {t.TICID}  ·  TESS", transform=ax.transAxes,
                weight="bold", color=blue, fontsize=9.4)
        label = "individual PSF" if psf else "DR24"
        ax.text(.985, .83, f"ZTF {t.band[-1]}  ·  {label}", transform=ax.transAxes,
                ha="right", color=rust, fontsize=9.4, weight="bold")
        ax.set(xlim=(-13, 13), ylim=(-4.3, 4.3), xticks=[-12, -6, 0, 6, 12], yticks=[-3, 0, 3])
        if i:
            ax.set_xlabel("Minutes from the common barycentric centre", labelpad=7)
    fig.text(.022, .465, "Flux change (%)", va="center", rotation="vertical")

    ax = fig.add_subplot(grid[:, 1])
    x = np.r_[1., np.sort(maxima), 4.15]
    y = (len(maxima) - np.searchsorted(np.sort(maxima), x) + 1)/(len(maxima)+1)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dde4e7", lw=.8)
    ax.step(x, y, where="pre", color=blue, lw=2)
    ax.axvline(4, color=ink, ls="--", lw=1.2)
    ax.text(3.92, .9, "Required score  4", ha="right", fontsize=9.5)
    ax.scatter(peak, rank, color=rust, s=44, zorder=4)
    ax.text(peak+.18, rank, f"Observed  {peak:.3f}\n{rank:.1%} at least this high",
            va="center", color=rust, weight="bold", fontsize=9.5)
    ax.set(xlim=(1, 4.16), ylim=(-.01, 1.04), xticks=[1, 2, 3, 4])
    ax.set_yticks(np.arange(5)/4, ["0%", "25%", "50%", "75%", "100%"])
    ax.set_title("Fraction of 9,999 scans reaching each score", loc="left", fontsize=10.2,
                 color=ink, weight="bold", pad=10)
    ax.set_xlabel("Maximum score across 3,473 trials", labelpad=7)
    fig.savefig(ROOT / "arrivals.png", dpi=170)


if __name__ == "__main__":
    main()
