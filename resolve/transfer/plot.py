"""Show empirical intervals on one axis for the matched comparison."""
from measure import HERE, TARGET, np, pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = pd.read_csv(HERE / "samples.csv.gz")
parts = []
for k in [0, 1]:
    z = data[data.side == k].set_index(["epic", "shift"])
    ratio = z.energy/z.energy.groupby(level=0).transform("first")
    parts.append(z[ratio.between(.8, 1.2)])
d = parts[0].join(parts[1], how="inner", suffixes=("", "_late"))
d["score"] -= d.score_late
d["star_A"] -= d.star_A_late

fig, ax = plt.subplots(figsize=(10.2, 4.7))
teal, navy, orange = "#10858a", "#153954", "#cc5924"
ax.axvline(0, color="#a6b6bf", lw=1.2)
labels = ["22 controls, early", "22 controls, late", "HD 139139, early",
          "HD 139139, late", "HD 139139, |early − late|"]
for j, frame in enumerate([*parts, *parts, d]):
    if j < 2:
        stars = frame.drop(index=TARGET, level="epic")
        counts = stars.groupby(level=1).size()
        both = stars.assign(added=stars.score+stars.full).groupby(level=1)[["score", "added"]].median()
        both = both.loc[counts >= 11]
    else:
        both = frame.loc[TARGET].copy()
        both["added"] = both.score + both.star_A
    if j == 4:
        both = both[["score", "added"]].abs()
    obs = both.score.loc[0]
    for k, (key, color) in enumerate([("score", navy), ("added", teal)]):
        a, b, c = both[key].iloc[1:].quantile([.01, .5, .99])
        y = 4-j+.13-.26*k
        ax.plot([a,c], [y,y], color=color, lw=4, solid_capstyle="round",
                label=["Unchanged", "Loss injected"][k] if j == 0 else None)
        ax.plot(b, y, marker="|", ms=12, color=color, mew=2.2)
    ax.scatter(obs, 4-j, s=90, c=orange, edgecolor="white", lw=1.2, zorder=5,
               label="Observed" if j == 0 else None)
    ax.text(2.27, 4-j, f"{obs:+.3f}", va="center", ha="right", color=orange, fontweight="bold")
ax.set(yticks=np.arange(4,-1,-1), yticklabels=labels, xlim=(-2.2,2.36), ylim=(-.6,4.6))
ax.set_xlabel("Wing deficit relative to the published depths", labelpad=7)
ax.set_title("K2 wing light at the original and shifted times", loc="left", fontsize=15, color=navy, pad=12)
ax.spines[["left","right","top"]].set_visible(False)
ax.tick_params(axis="y", length=0, pad=10)
ax.legend(ncols=3, loc="upper center", bbox_to_anchor=(.5,-.17), frameon=False)
fig.tight_layout()
fig.savefig(HERE / "transfer.png", dpi=155, bbox_inches="tight")
