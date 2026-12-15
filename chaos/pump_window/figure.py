"""Plot the complete design grid and the later continuous run."""
import json
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter
import numpy as np
from physics import HERE

grid = json.loads((HERE/"grid.json").read_bytes())
data = json.loads((HERE/"validation.json").read_bytes())
ink = "#172f49"
plt.rcParams.update({"font.family":"DejaVu Sans", "axes.labelcolor":ink, "text.color":ink,
                     "xtick.color":ink, "ytick.color":ink, "font.size":10.5, "axes.edgecolor":"#ccd6e2"})
cmap = LinearSegmentedColormap.from_list("score", ["#af4930", "#f7e4c9", "#eef4ec", "#0c756c"])
fig = plt.figure(figsize=(12, 7.3))
fig.text(.065, .938, "Can a weak kick steer the pumped oscillator?", fontsize=18, weight="bold")
fig.text(.065, .892, "Expected correct signs per scheduled opportunity   ·   weak outputs count as losses   ·   2.8125° readout noise", fontsize=11)
for j, scale in enumerate((1, 2, 4, 8)):
    ax = fig.add_axes([.072+.239*j, .506, .188, .295])
    z = np.array([r["gross"] for r in grid if r["s"] == scale]).reshape(4,4)
    ax.imshow(z, vmin=.6, vmax=1., cmap=cmap, aspect="auto")
    ax.set_xticks(range(4), ["1", "1.2", "1.5", "2"])
    ax.set_yticks(range(4), ["1", "1.25", "1.5", "2"] if j == 0 else [])
    ax.set_title(f"Cycle duration  ×{scale}", fontsize=11.5, weight="bold", pad=10)
    ax.tick_params(length=0, pad=5)
    if not j:
        ax.set_ylabel("Damping factor", labelpad=8)
    for i, k in np.ndindex(z.shape):
        ax.text(k, i, f"{100*z[i,k]:.1f}", ha="center", va="center",
                color="white" if z[i,k] > .94 or z[i,k] < .66 else ink,
                weight="bold" if (j,i,k)==(3,3,2) else "normal")
    if j == 3:
        ax.add_patch(plt.Rectangle((1.53,2.53), .94,.94, ec="#ffcb58", lw=2.2, fc="none"))
fig.text(.518,.435,"Integrated pump coefficient relative to the original", ha="center")
fig.text(.068,.367,"Independent validation on 8,192 uninterrupted streams", fontsize=12,weight="bold")
ax = fig.add_axes([.082,.095,.725,.23])
ax.spines[["top","right"]].set_visible(False)
for k, name, color in [("selected", "Selected", "#0a786e"), ("original", "Original", "#b94c31")]:
    ss = data[k]["stream"]
    ax.plot(range(1,33), [r["gross"] for r in ss["rows"]], color=color, lw=2.15,marker="o",ms=2.8)
    ax.text(32.8, ss["gross"], f'{name}   {ss["gross"]:.2%}', va="center",color=color,weight="bold")
ax.axhline(.8574753,color="#718399",lw=1,ls="--")
ax.text(32.8,.8574753,"Passive   85.75%",va="center",color="#526780")
ax.set(xlim=(1,32),ylim=(.6,1.02),xticks=[1,4,8,12,16,20,24,28,32],yticks=[.6,.7,.8,.9,1.])
ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
ax.tick_params(length=0, pad=6)
ax.set_xlabel("Packet number",labelpad=7)
fig.savefig(HERE/"sweep.png",dpi=154)
