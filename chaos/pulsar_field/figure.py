"""Plot the measured pulse displacement, per-spin power and field predictions."""
from acquire import HERE, N, FS, np, pd, json
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#a7b6c0", "text.color": "#142b42",
                     "axes.labelcolor": "#263f52", "xtick.color": "#38566b", "ytick.color": "#38566b"})
colors = ["#206696", "#078677", "#c45e30"]
fig, ax = plt.subplots(1, 3, figsize=(14.6, 4.65))
fig.subplots_adjust(left=.065, bottom=.21, top=.73, right=.985, wspace=.37)
fig.text(.032, .907, "B1642−03    |    A pulse clock without a stable field reference", size=18, weight="bold")
fig.text(.032, .837, "Dwingeloo, 438 MHz    •    Single observation, 8 January 2023    •    Nonoverlapping samples", color="#3e6076")
gate = pd.read_csv(HERE/"gate_shapes.csv")
peak = json.loads((HERE/"pilot.json").read_text())["aligned"]["peak"]
for i, (start, df) in enumerate(gate.groupby("start")):
    ax[0].plot((df.frame-peak)*N/FS*1000, df.aligned, label=f"Rotations {start}–{start+31}",
               lw=1.6, color=colors[i])
ax[0].axvspan(-15.9232-6.5536, -15.9232+6.5536, color=colors[1], alpha=.10, lw=0)
ax[0].axvline(0, color="#677984", ls="--", lw=1)
ax[0].set(xlim=(-42, 22), xlabel="Time from original gate (ms)", ylabel="Folded power (robust scales)")
ax[0].legend(frameon=False, loc="upper right", fontsize=8.5)
sizes = []
for i, st in enumerate("DEF"):
    y = pd.read_csv(HERE/(st+"_spin.csv")).all_robust.to_numpy()
    pos = np.arange(32)+i*36
    ax[1].scatter(pos, y, color=colors[i], alpha=.8, s=12, lw=0)
    ax[1].hlines(y.mean(), pos.min(), pos.max(), color=colors[i], lw=2.5)
    sizes.append(pd.read_csv(HERE/(st+"_phase.csv")).iloc[0])
ax[1].axhline(0, color="#758594", lw=1, ls="--", zorder=-1)
ax[1].set(xticks=[15.5, 51.5, 87.5], xticklabels=["D", "E", "F"],
          xlabel="32 rotations in each block", ylabel="On minus off, median over channels")
ax[1].yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
ax[2].bar(np.arange(3), [s.projected for s in sizes], color=colors, width=.54)
ax[2].axhline(.5, color="#677984", ls="--", lw=1)
ax[2].text(2.34, .519, "Threshold", ha="right", size=9)
for i, s in enumerate(sizes):
    ax[2].text(i, s.projected+.016, f"{s.projected:.3f}", ha="center", size=10)
ax[2].set(xticks=[0, 1, 2], xticklabels=["D", "E", "F"], ylim=(0, .60),
          xlabel="D fit, E and F predictions", ylabel="Mean cosine at 432.098 MHz")
for a, title in zip(ax, ["Two folds place the gate earlier", "78 of 96 differences are positive",
                         "The phase forecast fails"]):
    a.set_title(title, fontsize=11, loc="left", weight="bold", pad=13)
    a.grid(axis="y", alpha=.17)
    a.set_axisbelow(True)
fig.text(.032, .035, "Source: CAMRAS / Clubdag, CC BY 4.0.   D, E and F begin at rotations 176, 420 and 610.   Horizontal bars in the middle panel show block means.", size=9, color="#496375")
fig.savefig(HERE/"phase.png", dpi=150)
