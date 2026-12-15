# Do masked running medians favour some planetary alignments?

This diagnostic follows the [original survey](../relay/protocol.md) and the [Kepler-27 shoulder](../nodes/test/shoulders.py) and [pixel](../aperture/ramp.py) investigations. We know that one selected system is sensitive to the filter. The original directions, scores and validation rule stand. We will not substitute any candidates. This plan precedes the survey-wide diagnostic calculations by this analyst.

## Paired reductions

1. Recompute the original PDC-SAP median scores in Q0–8 and Q9–17 for all 357 stars and 1,578 directions. Check them against the published survey tables as they become available. Use the same geometry, masks, support, four-time contrasts, quarter offsets, 9,999 rotations and coverage rules.
2. Replace only the local baseline with the intercept of an unweighted straight line fitted at cadence offsets −24 through +24, using at least seven valid measurements. Retain the original quality and transit masks. Compute the MAD scale separately in each quarter for each reduction and clip at ±5 as before. Check identical cadence and contrast support. Report any exceptional quarters. The straight line cancels a ramp through an asymmetric window but can respond differently to curvature, noise and outliers.
3. Report changes in signed standardized scores and ranks on common eligible directions. For the ten [frozen early selections](../relay/predictions.csv) show both early orders, retention in a descriptive top ten under the original one-per-host rule, and both later outcomes using the original criteria. Do not select or promote a different shortlist. Show the original equal-host population statistic, its line–line counterpart and a mixed comparison with the early median scores held fixed and only later fluxes refiltered. Use later rotations shared by all directions of one host. These sensitivity checks introduce no additional discovery tests.

## Isolating the transit mask

At each cadence let m be the median offset, in cadences, of usable samples in its 49-slot window. Let m₀ use the quality and finite-data mask alone. For a noiseless rising ramp of one flux unit per day on the cadence grid, the extra residual caused by applying the transit mask is exactly (m₀ − m) times 29.4244 minutes in days. A falling ramp reverses the sign. Calculate the weighted averages of this response in the direct flux and in the full four-time difference, preserving the original support everywhere. Report the signs, magnitudes and prevalence of offsets of at least two cadences. Real slopes can reverse within a quarter.

For measured flux, estimate the trend independently of the central window. Use medians of usable samples at offsets −48 to −25 and +25 to +48, requiring seven on each side. Divide their flux difference by the difference in the two median sample indices. Multiply by m₀ − m and divide by the original quarter MAD scale. Compare this prediction to the **unclipped median residual minus the line residual**, both in units of the original scale. Separately compare the median residual to one obtained with only the masked transit samples linearly bridged between good points for the baseline. This artificial bridge does not enter any score.

Count each host cadence once. A direct opportunity is a positive geometric weight with a usable four-time contrast in any direction before survey-wide cuts. All other supported cadences provide a comparison. Tabulate positive and negative predictions of magnitude at least 0.1 scatter units, sign agreement, observed shifts, and the same sign check with slopes rotated by half a quarter on the regular grid. Use the same rows for the paired sign check and count a tie as half. Report pooled descriptive rates and variation across stars. Adjacent exposures are correlated.

## Injections and limits

Use the ten original directions and three examples drawn without using flux scores. For each host take its eligible early direction with the largest sum of squared usable weights, breaking ties by source then destination. Sort these directions by the fraction of total usable direct weight with |m₀ − m| ≥ 2, then by KIC. Take the nearest rows to the 10th, 50th and 90th percentiles and remove duplicates. Keep those same directions in both halves.

* Numerically filter constant and positive and negative ramp inputs with and without transit masking. Check the analytic shifts and the line filter's cancellation.
* Add the visibility template to the real flux before detrending at −1, +1 and +5 times the original quarter median-based scatter for a fully illuminated cadence. Repeat both reductions and their rotations. Report changes in direct and four-time weighted sums divided by the injected amplitude times the sum of squared usable weights, and changes in standardized score. These responses include the effects of renormalization, clipping and flux landing in a control term.

The tests separate sensitivity to this filter from evidence for any astrophysical origin. A sign reversal, persistent correlation or failed injection alone cannot identify the cause of an individual event.
