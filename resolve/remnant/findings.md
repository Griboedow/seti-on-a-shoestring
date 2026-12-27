# LHS 1817 still projects positively after removing bad central pixels

[One missing pixel in September 2015](../visit/findings.md) made an apparent infrared decline unreliable. Could such pixels also produce the [weak 2014–24 W2 variation](../../five/remnant/findings.md)?

**Removing every scan with a bad nearest pixel leaves all four groups positive.** The weakest group falls from +0.422% to +0.308% of mean flux. But our [primary test](https://github.com/Griboedow/seti-on-a-shoestring/blob/699412e/resolve/remnant/plan.md) used the wider 1.5-pixel core. It removed 103 of 289 scans. One group then had just two eligible visits, below the required three. **The primary four-group test is inconclusive.**

![Shared-wave fits across veto radii and contributions to the original four group projections](masks.png)

A [comparison with 39 field stars](../attrition/findings.md) found the most pronounced decrease on LHS 1817. The remaining projection missed the field rank threshold at both larger radii.

## Which measurements survived?

We recovered [all 310 exposures](frames.csv) underlying the original scans and examined their [4.6 µm images and masks](images.csv.gz). At the [predicted stellar position](../../wings/shared.py), the nearest pixel was missing in 23 exposures and finite with [veto bit 21](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef) in four. We rejected an entire [scan](scans.csv) if any contributing frame had a nonfinite or [flagged pixel](flags.csv) centered within the stated radius. All images were available. We kept the original catalog fluxes for surviving scans.

The [visit fits](visits.csv) use the [spectroscopic orbit](../../epoch/fits.csv), a constant and two harmonics. The first cosine divided by the fitted constant measures how much brighter the fitted maximum phase from 2010 is than its opposite, divided by twice the mean. It does not locate a new peak. We kept the [original](../../five/remnant/plan.md) quality and coverage rules. Groups split visits 2–11 and 12–22 by parity as a proxy for scan direction. Visits within a group carry equal weight.

| Veto | Scans left | Eligible visits by group | [Weakest mean](scores.csv) | With [field correction](../../five/remnant/scales.csv) |
|---|---:|---|---:|---:|
| None | 289 | 5 / 5 / 6 / 5 | +0.422% | +0.462% |
| Nearest | 262 | 5 / 5 / 6 / 5 | +0.308% | +0.389% |
| 1 pixel | 232 | 5 / 5 / 6 / 4 | +0.177% | +0.290% |
| 1.5 pixels | 186 | 5 / 4 / 3 / 2 | Insufficient | Insufficient |
| 2 pixels | 129 | 2 / 1 / 1 / 0 | Insufficient | Insufficient |

At 1.5 pixels, 140 scans support individual fits. The four descriptive means are +0.611%, +0.431%, +0.500% and +0.431%. The same visits before exclusion gave +0.436%, +0.625%, +0.599% and +0.462%. Perpendicular sine terms change sign across groups. The three adequately sampled groups stayed positive across [3,996 clock and reference-phase draws](clocks.csv), as did all four groups under the narrower vetoes. We cannot reuse the original field rank after changing the sampling.

## How much came from flagged scans?

Hold the original fit weights and times fixed. Measure each scan's flux relative to that visit's retained weighted mean. The [flagged contributions](decomposition.csv) to the original four projections were +0.140, +0.239, +0.469 and +0.641 percentage points. The last accounts for 86% of the former +0.746% under that centering. Replacing flagged fluxes with the retained mean left +0.296%, +0.184%, +0.393% and +0.104%. [These sums](contributions.csv) depend on the assumed reference level. They cannot distinguish actual variation recorded on flagged scans from photometric error.

## What if all visits share a waveform?

We also [fitted all surviving scans together](pooled.csv), including sparsely sampled visits. Each visit has a free constant. Fluxes and errors are divided by that visit's weighted mean. The four harmonic coefficients are shared.

| Veto | Projection | Central 95% of 2,000 visit resamples | With field correction |
|---|---:|---:|---:|
| None | +0.639% | +0.360 to +0.950% | +0.656% |
| Nearest | +0.674% | +0.410 to +0.969% | +0.691% |
| 1 pixel | +0.617% | +0.338 to +0.933% | +0.645% |
| 1.5 pixels | +0.427% | +0.175 to +0.725% | +0.472% |
| 1.5 pixels, also omit September 2015 | +0.458% | +0.194 to +0.750% | +0.505% |
| 2 pixels | +0.191% | −0.059 to +0.506% | +0.250% |

At 1.5 pixels omitting any one visit gave +0.347% to +0.486% overall. The late odd group alone could change sign under one omission. At 2 pixels its pooled estimate is −0.398%. Resampling preserves group sizes. All overall fits succeeded, but up to four resamples per group were singular at 2 pixels and were omitted. The intervals describe variation between visits under a common waveform. The same observations enter all rows.

After [reflecting each visit's deviations](injections.csv) about its own mean at random, all four pooled groups were positive in 268 of 4,096 trials at 1.5 pixels. Adding 0.6%, 1% and 2% orbital cosines yielded 2,992, 4,029 and 4,096 passes. Adding a 1% twice-orbital cosine moved [pooled group projections](leakage.csv) by less than 0.0007 percentage points at this radius. The trials assume symmetric variability and fixed masks. They do not measure instrumental bias or discovery probability.

The same detector and known source remain in every comparison. The retained projection weakens as more surrounding pixels are excluded. Its origin is unresolved. A direct next check is to repeat these masks on matched stars observed in the same exposures to measure how often systematics give similar changes with radius. Independent full-orbit photometry could test whether the waveform recurs.

## Replay

From this directory with the [project dependencies](../../requirements.txt), run offline from the saved [native pixels](pixels.csv.gz) and catalog tables.

~~~sh
python flags.py
python model.py
python sensitivity.py
python verify.py
python plot.py
~~~

[Verification](verify.py) reconstructs masks, checks the previous 13 images, uses independent QR fits with explicit visit constants and repeats the primary pooled injections. To rebuild pixels run [images.py](images.py) first. It retrieves about 1.35 GB from NASA/IPAC IRSA or its public AWS mirror and checks the archived hashes. To regenerate frame IDs run the original [field extractor](../../five/remnant/extract.py) followed by [select_frames.py](select_frames.py). Aggregated exposure times, fluxes and weights reproduce the [289 original scans](../../floor/target.csv).

[Both targets](../README.md) · [All results](../../RESULTS.md)
