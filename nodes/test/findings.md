# Four published orbit models against later Kepler photometry

**None of the four forecasts passed.** Only Kepler-334 b → c had enough usable episodes in both halves. Its late one-sided rank was 0.0473 against a predeclared limit of 0.00357. Most of its late contrast came from the subtracted controls. Kepler-27 produced a striking late fluctuation despite missing the coverage cut. A [follow-up](mask.md) shows how the transit mask can turn a declining light curve into an apparent pulse in the predicted window.

The [forecast, published before the four later light curves arrived](https://github.com/Griboedow/seti-on-a-shoestring/commit/c8a997f), used all four [previously selected directions](../../relay/predictions.csv) with complete adopted states in [Judkovsky, Ofir & Aharonson (2024), Table 6](https://doi.org/10.3847/1538-3881/ad16e2). The ten original circular predictions stand unchanged. The two tests share observations, controls and some alignment times. They cannot validate one another.

## The four decisions

We kept the 2° half-angle, nine samples per exposure, both planet and star exclusion rules and the [original masks and four-time estimator](../../relay/protocol.md). The fitted orbits decide when a hypothetical beam from the first planet toward the second could reach us. The two control shifts still use the catalogue periods.

Each half must contain at least 12 episodes across four or more quarters with total usable squared weight at least 12. It must also have positive direct light, a positive contrast and positive contributions from at least four quarters. The late score must reach the top 0.05/14 of the 9,999 rotations plus the prediction. With this discrete test, at most 34 rotated scores may equal or exceed the forecast. Early ranks have no separate acceptance threshold.

| Direction | Episodes early / late | Positive quarters early / late | Direct sum early / late | Contrast score early / late | Formal outcome |
|---|---:|---:|---:|---:|---|
| Kepler-11 d → c | 9 / 10 | 2 / 4 | 15.66 / −5.56 | 1.73 / 2.17 | Both halves lack coverage, late direct light negative |
| Kepler-191 b → c | 7 / 8 | 4 / 4 | 10.29 / 10.30 | 1.88 / 1.95 | Both halves lack coverage |
| Kepler-334 b → c | 42 / 41 | 7 / 6 | 44.84 / 15.02 | 4.55 / 3.88 | Late rank 0.0473, adjusted 0.6622 |
| Kepler-27 d → c | 10 / 11 | 3 / 5 | 0.40 / 29.68 | −1.09 / 10.23 | Both halves lack coverage, early contrast negative |

The direct sum is the weighted, quarter-normalized flux at the predicted exposures. The score divides the full four-term numerator by the square root of the squared visibility weight. These have different normalizations. In [primary.csv](primary.csv) the original code assigns failed coverage a placeholder rank of 1 and z of 0. The [decisions](decisions.csv) apply those exclusions. [Descriptive ranks](descriptive.csv) allow the excluded cases to be inspected without changing the decisions.

### Kepler-334

The late numerator was 49.90. The direct term contributed 15.02. Subtracting two negative controls contributed another 34.72 and the double shift added 0.16. The [direct term by itself](direct.csv) changed from an early upper rank of 0.0004 to 0.1861 in the later data. Its weighted amplitude estimate after detrending fell from 36.4 to 8.8 ppm. The central 95% of the later rotation estimates spans −20.5 to +19.8 ppm. This is a reference distribution around random phases, without a confidence interval on actual transmitter power.

The late SAP rank was 0.1024. The second pointing correction gave 0.0487, similar to the PDC-SAP rank, without establishing an instrumental cause. Dropping Q11 or Q12 changes the PDC-SAP rank to 0.2203 or 0.0045 respectively. Neither meets the threshold. Alternative baselines gave 0.0350 and 0.0140 in the later half. All these checks are exploratory. [Quarter contributions](quarters.csv) and [other channels](diagnostics.csv) are available.

### Kepler-27

Without enforcing coverage, the late PDC-SAP contrast exceeds all 9,999 rotations. The early contrast has the opposite sign. Two windows shortly after masked transits supply 86.5% of the late direct sum. The local light level was falling. Because the median lacks samples from the gap, it predicts a baseline that is too low after the transit and too high before it. This biases both the direct term and two controls in the same direction. On the same late samples, using a local line or bridging the missing transit samples only for baseline estimation changes the descriptive upper rank from 0.0001 to 0.4599 or 0.3362. Both procedures retain most of the response to a synthetic pulse.

[![Kepler-27 mask effect, two light profiles, checks on other transit masks and injected light](mask_effect.png)](mask.md)

The [detailed diagnosis](mask.md) includes tests outside the decision windows. A smooth trend trained without the scored direct and control exposures reproduces about 60% of the late contrast. The remaining fluctuation is uncertain. This example illustrates how quarter rotations can underestimate chance coincidences when an observing window is tied to a gap in the data.

## Which alignments changed?

An episode is gained or lost when it shares no usable exposure centre with any episode in the other geometry. Counts use the same quarter masks and shifted control support. Exposure-level overlap allows a partial match even if the exact sub-exposure time differs.

| Direction | Circular → dynamical episodes, early | Gained / lost | Circular → dynamical episodes, late | Gained / lost | Late response of circular test to dynamical light |
|---|---:|---:|---:|---:|---:|
| Kepler-11 d → c | 20 → 9 | 0 / 11 | 24 → 10 | 1 / 15 | 0.314 |
| Kepler-191 b → c | 24 → 7 | 3 / 20 | 27 → 8 | 3 / 22 | 0.046 |
| Kepler-334 b → c | 44 → 42 | 0 / 2 | 68 → 41 | 0 / 27 | 0.437 |
| Kepler-27 d → c | 22 → 10 | 0 / 12 | 21 → 11 | 2 / 12 | 0.055 |

The last column uses the [same response definition](../method.md) as the earlier geometry audit, including all controls. The matched dynamical weights retain 97.3–100% of their own direct numerator before filtering. The main cost here is the small number of distinct usable episodes. See [overlaps](overlap.csv) and [all episode boundaries](episodes.csv).

## Sensitivity

We inserted a constant full-visibility amplitude into the real PDC-SAP data, multiplied by the fractional geometric visibility. We then reran detrending, noise normalization, clipping, the controls and the 9,999 rotations. At the exact predicted times Kepler-334 passed with an added 30 ppm. The other three could not pass even at 1,000 ppm because adding light cannot supply the missing episodes.

The original Kepler-334 noise realization already had a positive contrast. To assess dependence on that noise, we also moved the test and added signal together by 64 preselected quarter rotations, preserving masks and observed data. Counts below require **all** early and late cuts.

| Direction | Both halves eligible / 64 | Zero added | 30 ppm | 100 ppm | 300 ppm | 1,000 ppm |
|---|---:|---:|---:|---:|---:|---:|
| Kepler-11 d → c | 0 | 0 | 0 | 0 | 0 | 0 |
| Kepler-191 b → c | 0 | 0 | 0 | 0 | 0 | 0 |
| Kepler-334 b → c | 64 | 0 | 1 | 61 | 64 | 64 |
| Kepler-27 d → c | 6 | 0 | 0 | 0 | 0 | 1 |

Only Kepler-334 shows consistent sensitivity near 100 ppm in these trials. Its median later scatter was 95 ppm per long cadence, compared with about 615 ppm for Kepler-27. The shifted trials share the same stellar data and can break the association with transit masks. They calibrate the specified signal and sampling assumptions only. See [exact injections](injected.csv), [counts](sensitivity.csv) and [all shifted trials](shifted.csv.gz).

## Accuracy of the orbit clocks

The integrations used the [early epoch interpretation](../method.md) unchanged. We verified all four earlier responses. At looser numerical tolerance the largest sampled weight change on Kepler-27 was one ninth of an exposure. Tightening the relative tolerance from 2 × 10⁻¹² to 3 × 10⁻¹³ instead preserved **all 151,424 later grid weights** and every score. [Numerical comparisons](numerics.csv) and the [tighter run](precision.csv) separate integration precision from the physical uncertainty in the fitted orbits.

Only after recording [the scores and their hashes](scores.json) did we compare with later [Holczer et al. (2016) transit times](https://doi.org/10.3847/0067-0049/225/1/9). Of 517 times in the relevant quarters, 286 met the same quality requirements as in the early check. The comparison uses a different measurement pipeline on Kepler observations. Published orbit solutions can already incorporate the full mission.

| System | Usable times | Median absolute dynamical error | Median absolute catalogue error |
|---|---:|---:|---:|
| Kepler-11 | 59 | 5.14 min | 4.92 min |
| Kepler-191 | 61 | 17.59 min | 18.10 min |
| Kepler-334 | 82 | 14.63 min | 13.61 min |
| Kepler-27 | 84 | 15.25 min | 17.07 min |

There were 23 residuals exceeding three quoted timing errors. The largest discrepancy was 94.1 minutes for Kepler-334 b. All accepted transit centres fit inside the catalogue masks with room for a nominal transit and half an exposure, but the smallest margin was only 8.2 minutes. For the two relevant Kepler-27 c transits in Q10 and Q15 the model timing errors were 6.8 and 0.1 minutes in absolute value. The gap effect needs no hours-long timing error. No clocks were adjusted. See [per-planet checks](clock_accuracy.csv) and [the restricted timing sample](later_times.csv).

This test has little power for three of the four adopted geometries. Its negative outcome leaves other orientations, different beam widths and intermittent behaviour open.

[Reproduction and field definitions](reproduction.md) · [Local diagnostic plan](plan.md) · [Predeclared rules](../forecast.md)
