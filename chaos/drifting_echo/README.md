# A signed echo with a moving phase

**The predicted sign-switching pattern failed to repeat in three OH lines toward W3(OH).** All three had enough power in new parts of a February 2016 recording. Even the strongest score on either later stretch was below 0.074, against a minimum of 0.16. In simulations, following phase motion mattered greatly for reading signs. A chaotic illuminator and a random one gave similar sensitivity.

![Three measured line scores and two panels showing simulated receiver performance](motion.png)

## Why track the motion?

A relay can reuse an existing unpredictable wave by changing the sign of a delayed copy. Both a direct and a reradiated field would have to reach the receiver. A change of [only a few centimeters](../signed_echo/limits.md) in the difference between those path lengths can wash out the signed axis during a short measurement. The reference itself may be impossible to generate again. Tracking the relative phase eliminates the need to predict it from scratch.

The [receiver](design.md) correlates the wave against its delayed self, subtracts a static component and squares the result. A binary ±1 factor disappears on squaring, while the differential phase runs twice as fast. We use this to estimate motion without knowing the sign sequence. We then rotate the original products back and fit two opposite levels at a common symbol duration. Looking for the delay and rate first avoids favoring a longer averaging window merely because it has fewer samples. The fitted frequency corresponds to a path rate only under the coherent-copy model. A beat between two natural components or an instrumental copy can create a peak.

## An independent observing date

The [earlier calibration study](../maser_targets/README.md) selected 1665, 1667 and 1720 MHz in a 2016 GBT recording, using only blocks 2–9. Here A, B and C use blocks 16–31, 48–63 and 96–111 of that W3 scan. For each we processed the same block numbers in the HIP9480 pointing 355 s later, 9.36° away. Each stretch contains 8,072 complex samples per polarization and line after mixing and averaging, about 2.82 s. We verified 384 separate byte ranges totaling 100,417,536 bytes from [four archive files](../maser_targets/files.csv). The overlapping 1665 and 1667 raw inputs are counted once. Our [protocol](protocol.md) fixes the analysis after development on simulations based on different data from 2017.

| OH line | Delay on A | Differential frequency | [A score](A_scores.csv) | [B score](B_scores.csv) | [C score](C_scores.csv) | B / C empirical tails |
|---|---:|---:|---:|---:|---:|---:|
| 1665 MHz | 9.44 ms | −6.286 Hz | 0.139 | 0.029 | 0.029 | 1.000 / 1.000 |
| 1667 MHz | 2.45 ms | +2.707 Hz | 0.140 | 0.060 | 0.041 | 0.680 / 0.980 |
| 1720 MHz | 1.40 ms | −1.441 Hz | 0.141 | 0.074 | 0.061 | 0.345 / 0.655 |

Every [forecast](forecast.json) chose 5.59 ms on A. The moving axis could drift by two grid cells, about 0.087 Hz, between stretches. Both later scores in every line were below at least one of the two flank or other-direction controls. The tails compare fixed predictions with 199 randomized maxima across all three lines per stretch. No line cleared the discovery criteria either. The test addresses 0.2–10 Hz in either direction and a selected grid of delays and symbol rates. It does not exclude weak signals, acceleration, changes of polarization or other codes.

## Can the receiver actually read a sign?

After [192 development examples](development.csv), we ran [1,152 separate simulations](trials.csv) using the [previously measured 2017 spectra](../signed_echo/challenge.md). The receiver noise was independent of the source. We inserted delayed copies only of the modeled source and randomized the phase, symbol content and alignment in each of three stretches. The differential frequency stayed fixed across them. The benchmark requires the correct delay, correct duration, rate within 0.1 Hz and the local detector gates in all three stretches. It omits the astronomical attribution and surrogate cuts.

The simulations concatenate sixteen independent 512-sample crops before adding the moving path. Each real 2016 stretch contains 8,072 continuous averages. No new two-bit quantization or analog switching filter is simulated. These benchmarks describe the modeled receiver and do not calibrate the sensitivity of the 2016 telescope observations.

| Simulated copy field relative to direct field | Chaotic reference | Independent reference | Sign errors, accepted chaotic trials |
|---:|---:|---:|---:|
| 10% | 0/96 | 0/96 | No accepted trials |
| 20% | 25/96 | 24/96 | 1,104 / 14,233 |
| 40% | 82/96 | 83/96 | 2,519 / 47,792 |
| 80% | 96/96 | 96/96 | 744 / 56,948 |

In the same 82 accepted 40% trials, using the true symbol boundaries, the error rate fell from **48.3% with a fixed axis to 5.3% with tracking**. A whole-stretch sign inversion was allowed using the truth labels. These numbers are conditional on successful acquisition. The simulations provide no advantage specific to determining a chaotic trajectory. The [stationary detector](../signed_echo/README.md) had different checks and trial distributions, so its counts are not a head-to-head benchmark.

[Controls](sensitivity.csv) with no echo or a steady echo gave zero passes. An oscillating gain gave 8/96 and an eight-step timer with no input gave 74/96. A successful receiver still needs to distinguish actual new information from a periodic sequence. No symbols were decoded from astronomical data.

An [additional stress test](stress.md) found a more subtle ambiguity. A smooth random phase change, with neither a clock nor abrupt sign reversals, passed 24/96 times. A smoothly varying signed Gaussian multiplier passed 56/96 times. Both can repeatedly favor the same apparent symbol duration. Duration agreement alone can reflect a correlation time.

## Reproduction

Run `python verify.py` offline to recompute the selections, later forecasts, independent Fourier checks, 398 randomized comparisons, simulation totals and 12 example trials. The raw files use the same [two-bit packing](../maser_targets/plan.md) as the frequency scout. The [local plan](plan.json) and [selection record](lock.json) have no external timestamp. After the scout and the signed-echo study, run these commands to repeat the complete test.

```sh
python simulate.py
python survey.py train
python survey.py validate
python challenge_motion.py
python stress.py
python figure.py
python verify.py --raw --all-trials
```
