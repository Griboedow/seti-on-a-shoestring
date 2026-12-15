# Transit masks can turn smooth light variations into peaks or dips

**None of the ten published alignment predictions passed the later Kepler test with either baseline.** The choice of baseline did matter for selecting the ten. Only four of the original directions would have made the early list with a local straight line. We kept the published list intact.

The [survey](../relay/protocol.md) looked for excess optical light when two planets around another star were aligned. It compared each possible event with three times shifted by one or both orbital periods. We repeated this comparison for the same 1,578 directions in 357 systems, changing the local baseline from a running median to the value of a fitted line at the centre of the same 49-cadence window. We fixed the [audit protocol](protocol.md) after seeing a filter-sensitive case in Kepler-27. This is a sensitivity analysis of existing measurements.

![Scores under the two filters in each half, sign agreement with a prediction based on local slopes and the fraction of directions sensitive to the filter](audit.png)

## What causes the shift?

On a rising light curve, masking a transit on the late side of the window can move the median toward earlier, fainter samples. Subtracting that median leaves a bright residual. A falling curve reverses the sign. We measured how far the transit mask moved the median sample time relative to the quality mask alone. We then used the flux trend **outside** the filter window to predict the sign and size of the residual shift. The line cancels a steady slope even in an asymmetric window.

| [Cadence measurements](frequencies.csv) | Q0–8 | Q9–17 |
|---|---:|---:|
| Usable exposures at a possible alignment | 155,507 | 190,276 |
| Median time displaced by ≥2 cadences, about 59 minutes | 39.0% | 39.2% |
| Same displacement at other usable times | 28.5% | 28.8% |
| Predicted shift ≥0.1 in absolute units of quarter scatter, where estimable | 15.1% | 15.7% |
| [Sign agreement](signs.csv) with measured median minus line residual | 82.6% | 83.0% |
| Same comparison with the slope rotated by half a quarter | 47.7% | 50.8% |

Both signs occur frequently. The early sample has 9,546 positive and 10,211 negative predictions reaching the 0.1 threshold. The later counts are 12,516 and 12,629. The paired sign test uses 16,841 and 20,041 exposures with usable controls. Replacing only the masked transit samples in the median baseline by interpolation between good points gives 86.8% and 85.8% sign agreement. The shift also occurs away from alignments. Exposures are correlated and counted once per host before direction-level coverage cuts. These rates cannot be read as probabilities of false detections.

A unit rising ramp produces a positive mask contribution to the **full four-time contrast** for 463 early directions and a negative one for 527, with three zero. Later the counts are 539, 564 and three. The typical absolute contribution is the ramp's change over 10.5 minutes early and 9.2 minutes late. A linear trend would cancel in a direct four-time difference, but subtracting a moving median through changing gaps can break that cancellation. The numbers describe a unit-slope experiment. Actual slopes vary in time.

## How much did the results change?

| [Paired scores](scores.csv) | Q0–8 | Q9–17 |
|---|---:|---:|
| Eligible directions / hosts | 993 / 262 | 1,106 / 279 |
| Spearman correlation of standardized scores | 0.826 | 0.846 |
| Median absolute change in score z | 0.275 | 0.270 |
| Directions changing sign | 151 | 180 |
| Directions moving by ≥1 in z, up / down | 45 / 33 | 33 / 35 |
| Rotation rank ≤0.05 with median / line / both | 43 / 50 / 24 | 51 / 48 / 31 |

The fraction of alignment weight displaced by two or more cadences alone predicted little about the absolute change in z (Spearman −0.016 and +0.044). An [exploratory comparison](conditions.csv) also took account of the slope. We grouped stars into thirds by how often predicted shifts reached 0.1 at other times. From lowest to highest third, the mean fraction of directions moving by ≥1 in z was **1.8%, 3.5%, 14.6%** early and **0.3%, 2.8%, 12.0%** late, weighting stars equally. Noise, curvature and outliers can also affect the two filters differently.

The [four directions retained](frozen.csv) under the one-per-star rule were Kepler-11 d → c, Kepler-20 b → c, Kepler-370 c → b and Kepler-305 d → e. All ten had enough later coverage. **Kepler-27 d → c** fell from 10th to 306th among early directions (z 2.19 → 0.46). Its later z increased from 1.70 to 2.06, but the line-filtered weighted direct flux turned negative and the rotation rank of 0.0200 missed the required 0.005. The early sensitivity does not explain the entire later contrast.

The [population comparison](population.csv) used the same 960 directions on 254 stars. Its equal-star mean product of early and late z was 0.0431 with the median in both halves (rotation rank 0.1422), 0.0152 with the line in both (0.3547) and 0.0324 with the median early and line later (0.2094). None provides convincing evidence of persistence. The rotation test assumes timing exchangeability within quarters, an approximation when gaps follow the orbital clocks.

## Recovery and verification

On [13 test directions](examples.csv), constant and rising or falling synthetic curves reproduced the predicted median response and the line's cancellation to within 10⁻¹⁰. We also added an alignment signal to measured flux before detrending. The table gives the median fraction recovered in the four-time contrast. One unit of injected amplitude equals the original quarter scatter at full visibility.

| Injected amplitude | [Early median](early_injections.csv) | Early line | [Late median](late_injections.csv) | Late line |
|---:|---:|---:|---:|---:|
| −1 | 0.764 | 0.775 | 0.707 | 0.689 |
| +1 | 0.766 | 0.771 | 0.723 | 0.689 |
| +5 | 0.799 | 0.733 | 0.777 | 0.652 |

The recovered fractions measure signal attenuation. Both reductions can attenuate real light. For Kepler-27 the +1 gains were 0.383 and 0.505 early, 0.412 and 0.500 late. Filter sensitivity alone cannot diagnose the origin of a particular event.

The [early](early_checks.json) and [late](late_checks.json) checks reproduced all original rotation ranks and z to within 5 × 10⁻¹³, with identical usable support across filters. Both reductions lacked a usable scale in KIC 6278762 Q5, Q9 and Q13 and KIC 9950612 Q9. See [methods and reproduction](methods.md) for the controls, full tables and scripts.
