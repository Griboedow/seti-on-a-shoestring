# LHS 1817 on 24 September 2015

**Other nights predict the optical declines. Other infrared visits predict a rise.** The W2 discrepancy is common enough in held-out data that this night provides little evidence for a shared transient. Its two measurements have limited power to test a change of this size.

![Forecast and measured changes, with absolute error comparisons for other nights and visits](night.png)

## Why the agreement in direction is misleading

[Two NEOWISE scans and both MEarth telescopes](../../outside/coincide/findings.md) showed declines over 3.15 hours. The closest exposures missed each other by about 90 seconds. We knew the declines before [specifying this retrospective check](https://github.com/Griboedow/seti-on-a-shoestring/blob/0d95951/resolve/night/plan.md). The [spectroscopic orbit](../../epoch/findings.md) places the scans at phases 0.520 and 0.944. Tidal variation and active regions can change brightness during that interval.

We excluded **all 76 optical measurements** of that night and **all 11 W2 scans** of that visit from the first fits and their controls. Each series got its own orbital sine and cosine and a second pair at twice the frequency, allowing a double wave like that reported by [Winters et al.](https://arxiv.org/abs/2004.11225). We compared the same [20 optical exposures](../../outside/coincide/optical.csv) as before, using median brightness in each 15-minute window on either side of a scan. Values are 100 times the natural log of later divided by earlier flux. One point is about 1%.

| Series | Measured | Predicted | Training range, 95% | Measured minus predicted |
|---|---:|---:|---:|---:|
| MEarth 2 | −0.49 | −0.77 | −0.97 to −0.62 | +0.28 |
| MEarth 6 | −1.01 | −0.84 | −1.12 to −0.53 | −0.17 |
| Mean of the optical changes | −0.75 | −0.80 | −0.99 to −0.65 | +0.06 |
| W2, 4.6 µm | −1.38 | +1.45 | +0.81 to +2.17 | −2.83 |

The [training ranges](uncertainty.csv) describe 1,000 resampled forecasts, **excluding noise on this night**. We resampled nights jointly for the two telescopes, visits for W2 and a [spectroscopic orbit](../../epoch/rv.csv.gz) for each refit. Changing only the clock moved the W2 prediction by less than 0.01 points across the central 95%. The W2 rise persisted in every resampled fit. This does not imply a precise prediction of a single measurement.

## How well did the model work elsewhere?

Each [control forecast](forecasts.csv) also excluded the night or visit being predicted. We matched time separations using the [recorded rule](plan.md), keeping one comparison per optical night and weighting W2 visits equally. The two telescopes share weather, so we counted their [paired average](paired.csv) once per night.

* On 14 other paired nights, the model got the optical direction right 11 times. The absolute error was at least as large as on 24 September on **13 of 14 nights**. Median absolute error improved only slightly over predicting no change, from 0.43 to 0.40 points.
* Across 216 pairs from 20 other W2 visits, the direction was correct 66% of the time. Errors at least as large as 2.83 points occurred at a visit-weighted rate of **14.5%**. The 95th percentile was 4.91. Two comparison pairs from the [previous 218](../../outside/coincide/lags.csv) belonged to the excluded visit.
* The [sensitivity check](summary.csv) added an extra decline to each control contrast and required a negative error larger than the original 95th percentile of absolute errors. At 0, 1, 3 and 5 points, optical recovery was 0%, 36%, 100% and 100%. W2 gave **2%, 5%, 15% and 54%**. With only 14 paired nights the optical threshold is the largest observed miss. These are conditional recovery rates with overlapping training sets.

## Atmospheric and field checks

The W2 [field correction](../../five/remnant/scales.csv) used 42 and 41 comparison stars for the two scans. It reduced the miss from 2.83 to 2.71 points. The optical fits removed separate offsets for each night, meridian side, segment and instrument version. Adding airmass, common mode, image width and zero point changed the paired optical prediction to −0.01 points. Observing terms alone predicted +0.83 and gave the correct direction on only 8 of 14 other nights.

A [post-fit influence check](influence.csv) found a bright excursion in both telescopes on training night 2457336. Omitting that night changes the telescope 6 forecast with observing terms from +0.36 to −0.65. The orbit-only predictions retain their direction on every single training-unit deletion. All nights remain in the specified analysis. The optical fit is consistent with ordinary phase variation, but cannot distinguish it cleanly from observing effects.

## Could the weak infrared wave have reversed during this visit?

We [specified this follow-up](https://github.com/Griboedow/seti-on-a-shoestring/blob/eee8dbe/resolve/night/reversal_plan.md) after seeing the mismatch. We removed the two W2 measurements from their visit and asked what the other nine predict independently of that pair. The first cosine measures the component aligned with the [2010 maximum](../../five/remnant/findings.md). A negative value would indicate reversal of this component. It would leave the exact peak time uncertain.

| [Nine-scan fit](local.csv) | First cosine | Predicted change | Measured change | Error including noise on the pair |
|---|---:|---:|---:|---:|
| Original W2 | +1.16 ± 1.20 | +2.95 ± 3.34 | −1.38 | 3.69 |
| Field-corrected W2 | +1.99 ± 1.20 | +5.41 ± 3.34 | −1.26 | 3.69 |

**The remaining scans do not favor a reversal, but could easily miss one.** Both fitted signs stay positive across [4,096 clock draws](local_clocks.csv), which keep the measured fluxes fixed. Measurement noise matters much more. In the template learned from other visits, setting the first cosine to +0.6 predicts a rise of 1.32 points. Changing just that coefficient to −0.6 predicts a fall of 1.01. The observed pair alone is compatible with that fall. In [10,000 simulated visits per sign](reversals.csv) with independent Gaussian noise at the nine actual times, a true −0.6 wave yielded a negative estimate 68% of the time. Only **4.37%** cleared both two-error cuts on projection and predicted contrast. A true +0.6 wave passed those cuts in 0.72% of trials.

One discrepancy merits care. The field-corrected miss of 6.67 points was exceeded in just **4.7%** of [other pair deletions](local_controls.csv) by visit weight, compared with 11.9% before correction. The difference depends strongly on the calibration of an earlier scan. A [linear breakdown](impact.csv) shows that scan 63961b alone contributes +1.52 of the +2.45 points added to the forecast. Only 86% of control misses fit within twice the formal error after field correction, so nominal uncertainties understate the observed scatter. The 4.7% figure is descriptive and was examined after the mismatch was known. It does not establish a transient.

The same-night optical data could not resolve the question independently. After removing the two windows, 20 and 36 optical exposures remained. Their timing left the five fitted terms too dependent on one another. The weighted design condition numbers were 529 and 10.83, both above the fixed limit of 10.

## What to check next

[Direct image measurements](../visit/findings.md) revealed a bad pixel at the center of 63976a. The direction of the change depends on aperture size. Deciding whether the weak wave changes direction needs repeated measurements across both orbital halves with contemporaneous optical coverage. A pair near opposite phases gives little protection against irregular source variation.

## Reproduce

Run here with Python, NumPy, pandas, SciPy, Astropy and Matplotlib. The compact [2015 optical table](optical.csv.gz), [W2 scans](../../floor/target.csv), [field scales](../../five/remnant/scales.csv) and [orbital samples](../../epoch/rv.csv.gz) support offline replay.

```sh
python forecast.py
python evaluate.py
python uncertainty.py
python influence.py
python reversal.py
python verify.py
python verify_local.py
python plot.py
```

[The forecast](forecast.py) centers weighted data and regressors inside training groups. [Evaluation](evaluate.py) uses inverse empirical cumulative probabilities for weighted quantiles. [Resampling](uncertainty.py) uses all converged spectroscopic orbits as its sampling pool. [Influence](influence.py) omits one additional training unit per fit. [Local predictions](reversal.py) use the remaining measurements of each visit. [Direct fits](verify.py) include explicit group constants and independently recompute W2 barycentric times. [The local check](verify_local.py) compares the simulations to numerical Gaussian integrals. [The figure](plot.py) uses the resulting tables. Optional [`python extract.py`](extract.py) uses requests to rebuild the optical table from [checksummed MEarth files](../../redlight/manifest.csv).

[Both targets](../README.md) · [All results](../../RESULTS.md)
