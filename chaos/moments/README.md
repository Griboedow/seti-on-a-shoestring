# Can two copies reveal shape across a change of strength?

**At double strength, 160 of 192 simulated tent signals passed both checks.** Every correct pair detection retained the shape signature. Neither type of asymmetric shot noise passed both checks. But a simple stochastic process with one step of memory did so 62 times. The statistic tests a directional dependence shared by several generators.

## Why cross the two copies?

The [earlier calibration](../half_sample/README.md) lost nearly every double-strength example when it compared absolute moment vectors with a model trained at unit amplitude. Here we estimate the common power q by multiplying corresponding points in the repeated halves. We divide two lagged cross-products by q and a directional third moment by q to the power 3/2. Under a common positive gain, these ratios stay fixed. A minimum shared-power cut still applies. Independent errors would help this calculation, but both halves come through one telescope at different times. Background variability and selection of the frame phase can bias all three estimates.

The [protocol](protocol.md) fixes the ratios, limits, and alternatives before the new injections. Adjacent samples of each added reference are averaged before combining them with the data. The receiver finds the frame phase separately in each window and drops the final sample of each half to avoid crossing the boundary. It averages products across windows before taking ratios. Both later target visits must satisfy all four cuts and both comparisons must fail.

## What passed?

We used new random draws on the same six Green Bank extension fields as before. Each row has 192 placements across 32 frequency tiles per star. These are additions to measured, reduced intensity, with no new sky claim. The first gate searches for the tile and copy lag. The shape-only column evaluates the injected coordinates even if the first gate missed them. Amplitudes are in units of background rms before mixing.

| Reference | Pairs found | Shape alone | Both |
|---|---:|---:|---:|
| Tent, 0.5 rms | 14 | 25 | 3 |
| Tent, 1 rms | 140 | 161 | 132 |
| Tent, 2 rms | 160 | 192 | 160 |
| Uniform noise | 143 | 1 | 1 |
| Negative exponential | 141 | 1 | 1 |
| Reversed tent | 140 | 0 | 0 |
| Short asymmetric pulses | 104 | 0 | 0 |
| Longer asymmetric pulses | 38 | 0 | 0 |
| Logistic map | 141 | 113 | 94 |
| Gaussian innovations with nonlinear memory | 145 | 69 | 62 |

The longer pulses produced a median lag-two correlation of 0.662 across target scans, outside the ±0.24 cut. Unit-rms tent references gave 0.060. The low-amplitude limit remains severe. At half strength just three injections passed both gates. The previous trial used different random draws, so comparisons to that trial are descriptive.

## A counterexample to identifying chaos

For each time step t draw an independent standard Gaussian value Gₜ. Form a reference value Gₜ − (Gₜ₋₁² − 1)/2. This stochastic construction has no deterministic recurrence for the next value. Its ideal normalized directional moment after averaging is about 0.192, within the accepted range of 0.15 to 0.90. The logistic map also lands inside. Both alternatives have the same ideal lag-one and lag-two correlations as the mixed tent reference.

| Reference | Ideal directional moment | Median across unit-rms target scans |
|---|---:|---:|
| Tent | 0.478 | 0.427 |
| Reversed tent | −0.478 | −0.425 |
| Logistic map | 0.250 | 0.220 |
| Stochastic memory | 0.192 | 0.169 |

These controls were deliberately given the same repeated halves. The results describe ambiguity **within a known copy structure**. They do not estimate how often unrelated stars or terrestrial sources would produce such pairs.

## Replay

[Counts](counts.csv) · [Per-scan moments and gates](trials.csv) · [Frozen source hashes](lock.json) · [Receiver](evaluate.py)

Run `python verify.py` for offline checks on the numerical predictions, phase alignment, all 1,920 gate decisions and the summary. To regenerate from the [extension reductions](../extension/README.md), use the repository environment and run `python evaluate.py run`, then repeat verification. The supplied lock checks the sources before running. The [earlier simulator](../half_sample/receiver.py) checks reduction digests against the [interval audit](../intervals/README.md).
