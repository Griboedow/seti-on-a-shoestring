# How clean must the echo be to recognize the phase rule?

**Repeating each phase six times raised sign recovery from 74.6% to 89.6%.** There was still too little information to verify the two-step rule. This is a sensitivity experiment on the [same 740 giant pulses](../band_diversity/README.md) using simulated phase rotations.

| Pulses per state | States on both dates | True sign read correctly | Next observed sign predicted | One-step passes | Both horizons passed |
|---:|---:|---:|---:|---:|---:|
| 1 | 740 | 74.6% | 56.1% | 0/32 | 0/32 |
| 2 | 369 | 82.0% | 59.7% | 2/32 | 0/32 |
| 4 | 180 | 87.8% | 64.5% | 8/32 | 0/32 |
| 6 | 113 | 89.6% | 71.6% | 12/32 | 0/32 |

The receiver adds complex projections before measuring angles. The true sign column combines all eight bands. The forecast starts in four bands and targets a later sign in the other four. Percentages average dates equally. A pass requires both directions on both dates. Incomplete groups at the end of each frame are discarded.

Sixfold repetition reduced the [median absolute angle](angles.csv) of unmodified projections from 43–52° to 22–25°. But it left only **18 and 19 two-step pairs** per direction, below the required 24. A [random one-step mimic](../phase_magnitude/README.md) also passed the short test in 6/32 placements at this rate. None of the four rates passed both horizons on the unmodified sky. **None demonstrated sufficient sensitivity on these measurements.**

## A separate precision benchmark

For a single event per state we kept the timing, sample counts and before-pulse controls, replacing the measured tail projections with ideal phase sequences subject to independent Gaussian angle errors.

| Error standard deviation | Next sign accuracy | Two-step accuracy | Both horizons passed |
|---:|---:|---:|---:|
| 10° | 91.4% | 79.5% | 32/32 |
| 15° | 86.3% | 72.7% | 32/32 |
| 20° | 81.6% | 66.8% | 30/32 |
| 30° | 73.9% | 58.1% | 0/32 |
| 45° | 65.0% | 51.9% | 0/32 |

The largest tested error meeting the [fixed criteria](protocol.md) was 20°. The one-step mimic passed the shorter check in all 32 placements at 20° and 30° but never passed both. This separates these particular generators under a specific noise model. The observed median absolute angles are a different statistic. Ordinary propagation can give correlated, biased or intermittent phase errors. No universal precision limit follows.

## Reproduction

Run `python verify.py` offline to audit the frame grouping, check that rotating each pulse commutes with the sums, match the earlier one-pulse results and reproduce all [3,920 date-level trials](trials.csv). `python replay.py` uses the [local lock](plan.json) to generate the [full sensitivity grid](sensitivity.csv) and [control scores](controls.csv). The value −1 in `sd` denotes measured data. Starts reuse the same observations. The alternating sequence has one fixed alignment, with independent noise draws in the synthetic sweep.

Based on Nikhil Mahajan, [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We grouped calibrated projections, added common phase changes and tested forecasts.
