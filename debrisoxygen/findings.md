# Delivery history and the oxygen budget in planetary debris

**Six of 17 atmospheres have more oxygen than the nominal dry budget permits for material delivered within one Mg settling time. None clears the uncertainty threshold.** These are selected He-atmosphere white dwarfs with measurements of all four rock-forming elements. The [calculation](plan.md) allows *any* nonnegative delivery history of one fixed mixture within the chosen interval, rather than specifying the shape of the accretion rate.

The fraction of oxygen that can be supplied is bounded by the larger of two calculations, one burst today and one at the oldest allowed time. Each bound can be attained under the stipulated capacities. This works even when some elements sink more slowly than oxygen. The [numerical check](verify.py) covers 2,048 mixtures including continuous and discrete histories. The four mineral terms allow fully oxidized iron and a 25% proportional allowance for other constituents. This is a restricted chemistry. It does not bound oxygen arriving on a different schedule or in arbitrary other compounds.

| Maximum age in Mg settling times | Nominal shortfalls |
|---|---:|
| 0 | 13 |
| 0.25 | 12 |
| 1 | 6 |
| 3 | 0 |

## Which system is hardest to explain?

[WD 1425+540](https://arxiv.org/abs/1702.02868) led the [first comparison](primary.csv). Volatile-rich material at this star was reported before this test. Under the assumed budget the nominal minimum lookback is **2.48 Mg times** or 3.76 million years using the stored sinking times. This is the time required for the dry model to become possible, not an age estimate. The next largest bounds were 1.81 Mg times at SDSS J1242+5226 and 1.55 at WD 1232+563.

At one Mg time, minerals at WD 1425+540 supplied at most **33.8%** of the nominal oxygen. Only **94.4%** of 65,536 perturbations retained a shortfall, below the required 95%. None of the 17 passed this cut, its 17-target counterpart or the simultaneous two-error worst case. For WD 1425+540 removing the allowance gave 97.2%, increasing it to 50% gave 90.4%, and leaving iron unoxidized gave 98.3%. Allowing independent times per mineral gave the same 94.4%. At fixed lookback, decreasing every metal time by 20% while increasing the oxygen time by 20% reduced the fraction to 80.1%. These percentages describe sensitivity to independent Gaussian errors in the log abundances, not the probability of water.

## Carbon and alternative sinking times

We [froze the strongest case](forecast.csv) despite the failed cut. Allowing two oxygen atoms per measured carbon atom **before** maximizing increased its nominal capacity from 33.8% to **71.8%**. The fraction with a shortfall fell to **67.1%**. The minimum nominal age fell from 2.48 to 1.96 Mg times. Carbon dioxide can itself be a volatile. [All comparisons](comparisons.csv)

* Only four systems have measured carbon with positive errors and times. Four have upper limits and nine have no value. No limit is treated as a measured value.
* Seven systems are inside both He grids. The interpolated overshoot times reproduce the stored times for all seven to two parts per million or better. This verifies consistency, without providing an independent measurement. No extrapolation was used. We fixed gravity, effective temperature and calcium abundance at their catalog values for the sinking calculation.
* Without overshoot, the Mg time at WD 1425+540 is 0.719 million years in place of 1.520 million. At one Mg time the fractions are 93.6% without carbon and 65.9% with it. Neither grid yields a robust case. [Coverage](coverage.csv)

An [audit with the original published settling times](audit.md#oxygen) raised the dry shortfall fraction at WD 1425+540 to 98.2%. Including carbon lowered it to 75.0%.

## Files and reproduction

The [input compilation](https://github.com/andrewmbuchan4/PyllutedWD_Public/tree/9738ca37ca83710c9aca4b943701373686e07033) includes edited entries, missing measurements and alternative reductions. We use its [pinned tables](sources.csv) directly. The authors' current modeling software ignores the legacy times used in our first calculation. Names and literature labels in the primary table follow the compilation. The composition model here is our own. Do not generalize its counts to a population.

In this directory run `python budget.py`, `python checks.py` and `python verify.py`. The first run downloads the specified files. The suffixes 0, 025, 1 and 3 denote horizons. Budget values are capacity divided by observed oxygen. Fractions count draws with a shortfall. See also the [separate refractory test](material.md).
