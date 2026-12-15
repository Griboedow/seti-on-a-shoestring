# How often does the clock trigger on noise?

At the population cutoff, **119 of 12,288** synthetic series reached the required rank at lag one. Uniform ranks predict 120. At lag two, the control yielded 124. None of the 24 planned comparisons showed a significant excess after correction.

Each row covers 2,048 independent series of 1,024 rotations with no transmitted doublets. The [clock search](../protocol.md) maximizes over all 32 offsets on the observation and again on each of 4,095 phase draws. The two lags share the same series and draws. Counts include ties. The nominal 1% and 5% cutoffs correspond to ranks ≤ 40 and ≤ 204 of 4,096.

| Background | Lag 1 at 1% | Lag 1 at 5% | Lag 2 at 1% | Lag 2 at 5% |
|---|---:|---:|---:|---:|
| Uniform rank expectation | 20 | 102 | 20 | 102 |
| Gaussian white noise | 20 | 108 | 22 | 85 |
| Stationary AR(1), coefficient 0.85 | 17 | 96 | 15 | 87 |
| Eight-rotation bursts at 10× noise | 25 | 112 | 27 | 116 |
| Periodic gain, 32 rotations | 20 | 110 | 20 | 107 |
| Periodic gain, 37 rotations | 19 | 100 | 17 | 75 |
| Repeating 32-position pattern plus noise | 18 | 114 | 23 | 102 |

Bursts gave the largest excess at the population cutoff. The lag-two count of 27 corresponds to 1.32% with a 95% Wilson interval of 0.91% to 1.91%. Its one-sided binomial p was 0.0769 before correction. The [full results](calibration.json) include intervals and Bonferroni-adjusted p-values for every comparison.

These simulations check two rank thresholds at one record length. They leave the rare tail of the 65,535-draw individual screen untested. Real interference, persistent modes and dependence across sources can violate the assumptions behind the population count.

## Reproduction

The [simulation plan](plan.md) fixes the noise models, identifiers, seeds and comparisons. Each row in [ranks.json](ranks.json) contains the lag-one and lag-two ranks for a single series, in seed order within each condition. The simulation draws shifts as NumPy's default 64-bit integers, as in the [design experiment](../search/design.py). The [survey](../search/survey.py) draws 8-bit integers. Both generate uniform shifts from 0 to 7, with different sequences for a given seed.

From this directory, run `python calibrate.py --verify` to check the first and last trial of each condition and recompute all summary statistics from the saved ranks. The verifier also requires zero evidence from a constant stream and from an exact, noiseless 32-position repetition. Run `python calibrate.py` to regenerate everything. The full run took about two minutes on one CPU core with NumPy 2.4.4. No telescope data are needed.
