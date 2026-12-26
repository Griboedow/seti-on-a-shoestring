"""Show held-out cross-detector predictions for the simultaneous excursions."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from contrast import ROOT
from pointing import STARS

d = pd.read_csv(ROOT/"motion_trials.csv")
r = pd.read_csv(ROOT/"motion_coverage.csv")
q = pd.read_csv(ROOT/"motion.csv")
assert r.prediction.isna().sum() == 1
matched = [10123685, 10126981]
assert r[r.cadence.isin(matched)].prediction.notna().sum() == 4
for k in STARS:
    a = d[d.tic == k]
    assert len(a[a.top12]) == 12
    b = a[a.cadence.isin(matched)]
    assert np.all(b.measured*b.prediction > 0) and np.all(abs(b.prediction/b.measured) >= .5)
    for name in ["optical", "largest"]:
        c = a[a.top12] if name == "largest" else a[a.selected & (a.measured*(1 if k==STARS[0] else -1)>0)]
        result = q[(q.tic == k) & (q.subset == name)].iloc[0]
        np.testing.assert_allclose(1-np.linalg.norm(c.measured-c.prediction)/np.linalg.norm(c.measured),
                                   result.gain)
fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.7), sharey=True)
for ax, k in zip(axes, STARS):
    a = d[d.tic == k]
    ax.plot([-4, 4], [-4, 4], lw=1, color="#a6adbb", ls="--")
    ax.axhline(0, color="#dbdee2", lw=.8)
    ax.axvline(0, color="#dbdee2", lw=.8)
    common = a.cadence.isin(matched)
    for cut, name, color, marker in [(a.top12, "Largest other predictions", "#71869d", "x"),
                                     (a.selected & ~common, "Other optical peaks or dips", "#007669", "o"),
                                     (common, "Same two exposures", "#ce5523", "D")]:
        ax.scatter(-100*a.loc[cut,"prediction"], -100*a.loc[cut,"measured"],
                   color=color, marker=marker, s=42 if marker == "D" else 30, label=name)
    ax.set_title(f"TIC {k}", loc="left")
    ax.set_xlabel("Predicted flux change (%)")
    ax.set(xlim=(-4, 4), ylim=(-4, 4))
    ax.set_aspect("equal", adjustable="box")
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Measured flux change (%)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, fontsize=9)
fig.tight_layout(rect=(0, .08, 1, 1))
fig.savefig(ROOT/"motion.png", dpi=160)
