# Does a full-width MLc1 profile continue off target?

**There is a weak excess near the first prediction, with a much less convincing second observation.** The first profile is worth checking in an independent observation. The repeating radio background and the many ways of analysing an already selected event prevent a firm identification.

![1 kHz periodicity in the target scans and broad profiles in the intervening pointings](nearby.png)

## Why recheck these data?

The [earlier analysis](../offcheck/findings.md) primarily used a Gaussian sigma of about 13 Hz at MLc1. Its wider variant reached about 21 Hz. The [measured ON profile](../fastdrift/profiles.csv) has a median sigma of 39.66 Hz before the known sweep in each integration. We used that width and three interpolations fixed from ON data alone. The comparison pointings at HIP 12402 and HIP 12482 were 6.94° and 5.42° away, using the [pointing log](../offcheck/coordinates.csv). We did not include the last OFF scan beyond the ON sequence.

The published comparison windows and the earlier analyses were already available. The [local full-width test](design.md) came first, followed by a [supplemental control plan](comparison.md) in commit `f66eee0` before opening both full comparison blocks here. [The archive check](panels_off.csv) found exact agreement with every power sample in the two published 16 × 4,096 windows, all 131,072 values. This establishes that the samples came from the archived observations. The wider blocks provide a larger control population while retaining the same target pixels.

## Frequency and time controls

Each forecast fixes the frequency at the midpoint of each integration. The straight chord connects neighboring ON centers, the quadratic goes through all three, and the cubic Hermite curve also matches the measured slopes at every ON midpoint. The chord does not enforce the within-visit slopes. For example, the first OFF predictions of the chord and Hermite models differ by about 48 Hz on average. A high score near the chord cannot establish smooth continuation through the observing gaps.

[local.py](local.py) uses a Gaussian with the measured width plus sweep, with two symmetric references at six widths. Each row is ranked against translated positions and the rank is converted to a normal quantile. The equal-weight sum is divided by the square root of the row count. The two intervening scans are pooled without optimizing the frequency. The small-window controls use common translations and 100,000 trials shifting contiguous four-row groups independently. The larger upper-tail fraction is multiplied by three for the three paths. The table compares these [original-window results](local.csv) with the [full-block controls](off_wide.csv).

| ON forecast | Narrow window, pooled rank | Larger reference tail × 3 | Wider block, pooled rank | Wider translation tail × 3 |
|---|---:|---:|---:|---:|
| Straight chord | 7 / 3,483 | 0.0060 | 2,998 / 1,047,449 | 0.0086 |
| Quadratic | 9 / 3,482 | 0.0078 | 3,086 / 1,047,450 | 0.0088 |
| Cubic Hermite | 39 / 3,509 | 0.0333 | 7,514 / 1,047,456 | 0.0215 |

Those fractions are conditional on the filters, existing cadence and original event selection. Adjacent shifts are correlated over many native channels. The million entries in the wider comparison are not a million independent trials.

* The first comparison ranks 2,703 / 1,047,689 on its own using the chord. The second ranks 95,047 / 1,047,449. Both [halves](off_parts.csv) of the first observation are positive, with rank scores 2.12 and 2.21. The halves of the second score −0.18 and 2.08. Removing any one four-row group leaves a pooled score between 2.58 and 3.81.
* Reversing the time order of the forecast within each OFF gives 0.34 pooled, down from 3.11. The forward pooled score has an upper-tail fraction of 0.00056 in the nearby control region outside the central ±5.8 kHz and up to 100 kHz, 0.00108 at 100–500 kHz, and 0.00364 farther out. The [region controls](off_regions.csv) show that the background is not uniform.
* The [measured spectra](off_spectra.csv) retain an excess at the first OFF without subtracting two narrow reference windows. In a separate positive-only test with normalization by local 4,096-channel medians, the pooled chord rank fraction is a less impressive 0.0261. With symmetric references at 4, 6, 8 and 12 widths, the corresponding fractions are 0.0013, 0.0029, 0.0044 and 0.0049. The [matched profiles](off_profile.csv) show the displacement dependence.
* As an exploratory [check of analysis choices](off_choices.csv), we held the original pooled chord score fixed at 3.1145. Among common valid control positions, 0.43% reach that score in at least one of the three main paths. Giving each control position the choice of five backgrounds as well increases this to 4.06%. Allowing either individual OFF or their union increases it to 5.71%. This limited check still omits previous candidate selection and tests elsewhere in the project.
* A [diagnostic drift fit](off_rates.csv) at the forecast midpoint gives −1.04 Hz/s in the first OFF, close to the predicted −0.94 Hz/s. In the second it gives −0.30 Hz/s against −0.96 Hz/s. Optimizing over ±99 Hz of additional offset gives −1.03 and −0.54 Hz/s with −5.7 and −31.2 Hz offsets. These low-contrast, post-hoc fits have no precision implied by the grid steps. They do not update the detection scores.
* At 10% of the measured median ON peak, [injected aligned signals](local_recovery.csv) clear the small-window score gates in about 38% of translated backgrounds. At 25% the figure is about 98%. The calculation adds a fixed contrast to each row using the measured empirical distribution. It assumes persistent emission and the exact predicted trajectory.

## Could a repeated 1 kHz pattern explain this?

A separate [retrospective analysis](comb.py) in the upper panels reveals a strong frequency comb outside the original target line. Neither the MLc1 window nor cataloged peaks were used to measure it. The upper and lower halves of a 2.973 MHz block independently favor drift rates near those of two known narrow-line families.

| Target visit | MLc1 (Hz/s) | Lower-half comb (Hz/s) | Upper-half comb (Hz/s) | Upper-half power at the lower-half rate, relative to peak |
|---|---:|---:|---:|---:|
| 1 | −1.400 | −0.455 | −0.407 | 97.8% |
| 2 | −0.839 | −0.552 | −0.458 | 93.3% |
| 3 | −1.090 | −0.520 | −0.443 | 96.2% |

The [comb rates](comb_local_power.csv) use fine grid steps for visualization. The [transfer calculation](comb_local_transfer.csv) uses the same coarser grid for the measured repetition and 256 neighboring periods. No neighboring control attains the transferred minimum in any of the three target visits. This is a real background structure with a different change of speed from the target line. The [curves](comb_local_curves.csv) show why similar slow rates are hard to distinguish.

We also measured the chord-track contrast at 456 integer-kHz translations in the range from 13 to 240 kHz on both sides. These shifts preserve the nominal phase of the repeating background. The original MLc1 profiles exceed all such comparisons with relative power peaks of 9.20%, 11.65% and 4.88% above the receiver baseline. The first OFF is also higher than all 456 comparisons at 1.93%. Its strongest comparison is 1.62%. The second OFF is weaker at 0.80%, with 55 controls as high or higher. These [folded contrasts](comb_local_fold.csv) are receiver-relative estimates from the signed Gaussian filter, without absolute flux calibration.

A simple copy of the average 1 kHz pattern fits MLc1 poorly. Other interference, including isolated or nonrepeating features, remains possible. The first OFF feature is consistent with interference visible away from the target, but the tested data do not establish that it has the same source as MLc1. See the [main analysis](README.md) for reproduction and the prospective remote-band test.
