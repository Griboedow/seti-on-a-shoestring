# Does deleting a column erase confirmed transits?

**Sometimes much of the signal is lost.** Across twelve K2 observations the median retained fraction was 91% of the direct depth. It ranged from 23% to 134%. Only four observations had sufficient coverage and precision for the [predeclared comparison](https://github.com/Griboedow/seti-on-a-shoestring/blob/23f56f5/halo_control/protocol.md). None of these four met both alarm criteria, a recovered fraction below 50% and an upper rank below 0.01 for the discrepancy.

| Eligible transit | Retained fraction | Rank of direct minus inferred | Synthetic recoveries out of 256 |
|---|---:|---:|---:|
| K2-222 b | 0.473 | 0.049 | 192 |
| HD 106315 c | 0.680 | 0.119 | 228 |
| HD 89345 b | 0.998 | 0.500 | 176 |
| K2-330 b, Campaign 5 | 1.181 | 0.786 | 150 |

The direct image detected all twelve known signals at upper rank below 0.01. The reconstruction alone met that threshold in just two cases. The conditional injections keep the rejection mask fixed and dim the full stamp by the measured direct depth. A source maintaining constant spatial shape is easier to recover than some real transits. The real cases are the stronger test.

The two systems in Campaign 15 itself retained 57% for the shallow planet HD 137496 b and 83% for K2-406 b. The first is noisy. Only five template exposures survived the common cut in the second, where routine outlier rejection is a poor match to a deep transit. Wolf 503 b retained only 23% with substantial scatter. The data do not establish a universal detector test. The four eligible cases are too few to assign a false alarm rate to [HD 139139](../halo/findings.md). They have different detector positions, illumination patterns and timing.

## Reproduction and limits

Use the published [NASA Exoplanet Archive snapshot](archive.csv) to preserve the inputs. The optional `sample.py` repeats a live query and can return changes. Run `python fetch.py` and `python control.py` after the [HD 139139 calibration](../halo/findings.md#reproduction). Remove only locally generated JSON caches in this study's scratch folder before a fresh rerun. The 11 [K2 products](inputs.csv) total 136.3 MB. Campaign 10 uses the long segment C102. Both planets of HD 106315 share a stamp. Two K2-330 observations share the same star. No independence across these cases is assumed.

We use the median brightest integrated column and a rounded vertical light centre to place the shape features on each stamp. The two nearest outer columns have the same indices relative to the removed column as on HD 139139. The generalization is checked against the original data to numerical precision. The [full table](results.csv) gives every observation, including the number of columns with a median image pixel above 165,000 electrons per second as a brightness proxy. The threshold is descriptive. It cannot establish saturation for each channel. Time-shift controls retain the actual transit signals. For periodic box trains the shifts can often align with another transit, reducing discrimination. The exposure and precision criteria select controls with enough leverage to compare the two measurements.
