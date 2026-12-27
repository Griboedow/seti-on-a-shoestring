# A weak W2 wave survives a different measurement of the late images

**The 2014–24 image sums give +0.471% at the old LHS 1817 peak.** The catalog gives +0.327% on the same 148 scans. We find a similar component with three apertures and after omitting any one visit. Only four comparison stars met the coverage rule. The two measurements share the same WISE photons and neither establishes the cause or the precise period.

![Direct and catalog projections with visit resampling intervals, and the two opposing predictions in December 2027](direct.png)

## From pixels to visits

We [planned](plan.md) a direct measurement after seeing the [catalog mask check](../remnant/findings.md). We checked all [310 images and 310 masks](../remnant/images.csv.gz) and measured a fixed field in each visit. Two exposures put the target too close to the edge for the sky ring. Of the 308 other frames, only 24 had an entirely clean 3.5-pixel aperture. The strict 3.5 and 5 pixel cuts left no visit with a usable field calibration. The strict 2 pixel cut gave +1.053% from just 70 scans, below the coverage requirement.

The [2010 method](../detector/findings.md) allows a small correction based on other stars for **off-center** missing light. We vetoed saturation and any missing pixel within 1.5 pixels of the center. All 21 visits had at least 48 [hole tests](checks.csv) at 3.5 pixels. The largest of the 21 visit-level 90th percentiles of absolute error was 0.823%, below the 1.5% requirement. This checks the reconstruction of removed pixels only. At 5 pixels 14 visits lacked the required 20 tests.

For the primary radius 167 target frames survived. We required every frame of a scan, averaged repeats and gave each scan equal weight. For each of the [21 visits](target.csv) we divided by its own mean. We fit a constant per visit and two shared harmonics. The first cosine measures the component aligned with the [2010 W2 peak](../../epoch/fits.csv), expressed as a fraction of mean light. The ranges use 5,000 resamples of whole visits within the four season and time groups.

| [Measurement](scores.csv) | Scans | First cosine | 95% resampling range |
|---|---:|---:|---:|
| Direct, 3.5 pixels | 148 | +0.471% | +0.198 to +0.761% |
| Same scans, profile-fit catalog | 148 | +0.327% | +0.048 to +0.605% |
| Direct minus catalog | 148 | +0.144% | −0.099 to +0.390% |
| Direct, 2 pixels | 161 | +0.479% | +0.114 to +0.816% |
| Direct, 5 pixels | 151 | +0.466% | +0.209 to +0.732% |

The primary [single-visit deletions](omissions.csv) gave +0.406 to +0.531%, including +0.514% without the [2015 coincidence](../visit/findings.md). All four pooled groups were positive. The perpendicular component changed sign between the earlier and later groups. Before field calibration the primary sums gave +0.325%, with frame offsets alone +0.346%. The modeled gain itself projects at −0.147%. The result therefore depends in size on the calibration.

[Extending the veto](../dilution/findings.md) from 1.5 to 2 pixels on these 148 scans leaves +0.416% from 127 direct sums. The same 127 dates give +0.223% in the catalog with equal weights. The two decreases are consistent with one another under random deletions.

## How unusual is it?

The primary measurement met the coverage, resampling, deletion and aperture criteria. **The field test is inconclusive.** Only four of [53 measured controls](stars.csv) had at least 120 complete scans in 15 visits, below the planned ten. Two were within half a magnitude. Their projections were −0.218% and +0.239%. The other two gave −0.067% and +0.073%.

The four controls' 95th percentile was +0.214%. Adding a 0.6% wave with a Gaussian pixel response at [32 phases per star](trials.csv) produced 128/128 scores above that threshold. Unmodified observations cleared it in 21/128 trials, exceeding the allowed 10%. Phases on one star share noise. The [wider field test](../attrition/findings.md) uses catalog fluxes and different coverage. The surviving catalog projection missed the planned rank among 39 comparison stars at both wider veto radii.

## Which clock predicts other visits?

In a [second test](predict_plan.md) we froze the [two 2010 phases](../../pair/clock/clocks.csv). We withheld one visit at a time, learning a double wave at twice the orbital frequency and a nonnegative amplitude for the selected clock from all remaining visits. We compared **within-visit** changes relative to the measured mean. Each row gives the reduction in summed squared prediction error from constant light.

| [Held-out data](predictions.csv) | Double wave alone | Plus orbit, 7.43827 h | Plus seasonal alias, 7.45092 h |
|---|---:|---:|---:|
| Primary 3.5 pixels | 6.17% | 11.27% | 9.86% |
| Catalog, same scans | 1.22% | 3.05% | 1.06% |
| Direct 2 pixels | 3.56% | 6.11% | 4.68% |

The orbital model beat the seasonal one on **11 of 21** primary visits, winning against all three alternatives on six. Visits 20 and 14 provided 32% of the squared separation of the two centered waveforms. [Removing visit 18](deletions.csv) and repeating all fits reversed their ranking. The orbit won 14 of 21 head-to-head comparisons in the catalog and 12 of 21 at 2 pixels.

We [reversed each visit's deviations](recovery.csv) at random and added either 0.47% wave or neither. Of 4,096 trials per case the right model beat all three alternatives 1,950 times for an orbital wave and 1,857 times for the seasonal wave. With neither, one of the clocks won 195 times. Both recovery rates fall short of 80%. These tests assume symmetric noise and fixed sampling. Earlier work used these data to select the clocks.

## When the predictions disagree

At the [nearest orbital maxima](opposition.csv) to the next half-cycle separations the two predictions differ by **0.94 percentage points** if the 0.47% signal retains its phase and strength. The times are BJD TDB, referred to the solar system barycenter.

| Date in 2027 | Predicted orbital maximum | Seasonal prediction |
|---|---:|---:|
| June 19 | 2461576.32599 | Near minimum |
| December 19 | 2461758.87359 | Near minimum |

These are model epochs, without a visibility check or an allowance for phase drift. A full orbit of precise, unsaturated measurements near either date would cover both extrema. Repeating on another night would help separate a periodic signal from activity. The [independent SPHEREx measurements](../../outside/spectrum/findings.md) could not distinguish the two weak predictions.

## Reproduce

Run [project.py](project.py), [predict.py](predict.py), [verify.py](verify.py), [verify_predict.py](verify_predict.py) and [plot.py](plot.py) with the [project environment](../../requirements.txt). The checks use explicit visit intercepts, pairwise contrasts, independent time reconstruction and constrained fits. [Field sums](field.csv) and [photometry](photometry.csv.gz) support offline replay. To regenerate them, first cache the [NEOWISE images](../remnant/images.py) and run [extract_all.py](extract_all.py). The extraction checks all hashes and compares visit 5 to the [earlier extraction](../visit/photometry.csv.gz). Image credit to NASA/JPL-Caltech and IPAC.

[Both targets](../README.md) · [All results](../../RESULTS.md)
