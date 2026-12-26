# Does one pole fill in the gaps left by the other?

**The February prediction failed in March and April.** ASKAP J1839−0756 produces main pulses and weaker interpulses separated by about 3.2 hours. We looked for a shared shutter schedule in which a bright part of the main pulse would predict a dip in the interpulse. The [plan](plan.md) fixed the test around the published arrival of each pulse. This experiment checks short fluctuations within the broad peaks.

![The 40 s offset selected in February gives negative scores on both later dates.](profiles.png)

Each curve at the top is the mean of the two frequency halves after blank subtraction, scaled to its own peak. The April gap lies in the main pulse. For the test we removed a 90 s running mean separately from each half and compared **different** frequency ranges between pulses. Each score is the smaller of the two negative correlations. The shaded region is the allowed February lag search. Its best offset was at the boundary, 40 s later in the interpulse.

| Date in 2024 | Receiver | Paired 10 s cells | Low to high | High to low | Score in displaced windows |
|---|---|---:|---:|---:|---:|
| 6 Feb | ASKAP | 44 | +0.167 | +0.218 | +0.055 |
| 15 Mar | ASKAP | 44 | −0.051 | −0.021 | −0.160 |
| 29 Apr | ATCA | 30 | +0.404 | −0.064 | +0.054 |

In April only one comparison exceeded the 0.30 requirement. Both were needed on **each** later date. Of the 1,936 pairs of [circular shifts](scores.csv), 977 matched or beat the sum of the [two validation scores](transfer.csv). These ranks depend on the assumed exchangeability of shifts. Different pulse envelopes, calibration gaps and ordinary magnetic coupling can all affect them.

## What would have passed?

[Simulated shutters](injections.csv) removed a chosen fraction of a smooth pulse model from roughly half the cells, with opposite choices on the other pole. At 30% depth the search recovered the planted zero offset and passed 62/64 trials. At 80% and 100% it passed 64/64 each. Independent schedules at full depth passed 0/64. Identical schedules on both poles passed **2/64 at incorrect offsets**. The simulation assumes a common grid and perturbs measured medians. Four padding cells per frequency half before the April main pulse lacked sufficient neighbors to estimate the model, so we left those cells unchanged. This choice followed the coverage check. It affects only simulations.

## Data and replay

From this directory run `python search.py`, `python verify.py` and `python figure.py` with the [repository environment](../../requirements.txt). The [profiles](profiles.npz) have axes for date, pulse or control window, main or interpulse, frequency half and padded time. Run `python reduce.py` to rebuild from [six checked files](inputs.json) (~197 MB). It reads array literals without executing the source pickle instructions.

Derived channel medians, scores and simulations use [Lee et al.](https://arxiv.org/abs/2501.09133), [Zenodo data](https://doi.org/10.5281/zenodo.14043008) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [original analysis](https://doi.org/10.1038/s41550-024-02452-z) identified the interpulses and supplied their own timing estimates.
