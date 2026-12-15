"""Measured contrasts and controlled receiver benchmarks."""
from data import HERE, np, pd
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

blue, teal, red, gray = "#195689", "#008372", "#bf5428", "#526777"
plt.rcParams.update({"font.family":"DejaVu Sans", "axes.spines.right":False, "axes.spines.top":False,
                     "axes.edgecolor":"#b3c2ca", "axes.labelcolor":"#264357", "text.color":"#17374a",
                     "xtick.color":"#42586d", "ytick.color":"#42586d", "font.size":10.2})
fig, axes = plt.subplots(1, 3, figsize=(14.5, 5))
fig.subplots_adjust(left=.06, bottom=.22, top=.73, right=.985, wspace=.34)
fig.text(.032,.907,"Signed echoes in OH emission", weight="bold", size=19)
fig.text(.032,.837,"Green Bank Telescope   /   4 OH line windows   /   2.86 s in each partition", color=gray, size=11)
ax = axes[0]
r = pd.read_csv(HERE/"results.csv")
grid = np.arange(4)
for i,(key,title,color) in enumerate([("fit","Fit",blue),("near","Near",teal),("far","Later",red)]):
    ax.bar(grid+(i-1)*.23, r[key], width=.21, color=color, label=title)
ax.axhline(.25, ls="--", color=gray, lw=1.2)
ax.set(xticks=grid, xticklabels=["W3\n1665", "W3\n1667", "W3\n1720", "S269\n1665"], ylim=(0,.465),
       xlabel="Field and frequency (MHz)", ylabel="Lag-axis score R")
ax.legend(loc="upper left", ncol=3, frameon=False, handlelength=1, columnspacing=1.4, fontsize=9)
ax = axes[1]
s = pd.read_csv(HERE/"sensitivity.csv")
for key, label, style, color in [("chaos","Chaotic reference","o-",blue),("iid","Random reference","s--",red)]:
    z = s[s.case == key]
    ax.plot(z.amplitude, z.recovered/z.trials, style, color=color, lw=1.9, ms=5, label=label)
ax.set(xscale="log", xticks=[.05,.1,.2,.4,.8], xticklabels=["5", "10", "20", "40", "80"],
       ylim=(-.025,.61), xlabel="Copy field relative to direct field (%)",
       ylabel="Correct delay, duration and full pass")
ax.minorticks_off()
ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
ax.legend(loc="upper left", frameon=False, fontsize=9)
ax = axes[2]
t = pd.read_csv(HERE/"trials.csv")
d = t[(t.case=="chaos") & (t.amplitude==.4) & t.passed]
counts = pd.crosstab(d.width, d.fit_width).reindex(index=[16,32,64], columns=[16,32,64], fill_value=0)
matrix = np.array(counts)
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("ink", ["#eef4f7", "#70b8b2", "#086961"])
ax.imshow(matrix, vmin=0, vmax=31, cmap=cm, aspect="auto")
for i in range(3):
    for j in range(3):
        ax.text(j, i, str(matrix[i,j]), ha="center", va="center", weight="bold", fontsize=14,
                color="white" if matrix[i,j]>=20 else "#14384b")
ax.set(xticks=np.arange(3), yticks=np.arange(3), xticklabels=["5.59","11.18","22.37"],
       yticklabels=["5.59","11.18","22.37"], xlabel="Selected duration (ms)", ylabel="Actual duration (ms)")
for i,(a,title) in enumerate(zip(axes,["No later score reaches 0.25", "Similar recovery for both sources",
                                       "21 of 61 passes use too long a symbol"])):
    a.set_title(title, fontsize=11, loc="left", weight="bold", pad=12)
    if i < 2:
        a.grid(axis="y", alpha=.18)
        a.set_axisbelow(True)
fig.text(.032,.034,"Left, observed voltages.   Center, 96 paired simulations per level.   Right, accepted simulated chaotic copies at 40% amplitude. Repeated trials share measured spectra.", size=9, color=gray)
fig.savefig(HERE/"echo.png", dpi=150)
