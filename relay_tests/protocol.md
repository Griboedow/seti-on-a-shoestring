# What would the Kepler four-time contrast recover?

This is a sensitivity audit of the [two-planet survey](../relay/protocol.md), using its frozen [directions](../relay/planets.csv), masks, geometry, detrending and rotation schedule. The survey is already collecting its early half. The audit design precedes opening any of those photometric time series for this analysis. We use only locally cached Q0–8, never fetch observations and keep Q9–17 entirely outside the audit. No ranking or candidate selection will use this experiment.

## Coverage and cancellation

For all 1,578 directed pairs compute squared visibility weight on the complete early cadence grids, after one-sample quality and transit cuts, and after the full four-time support requirement. Apply the survey's coverage cut using the real time mask. Let w be the geometric weight, D the linear four-time contrast with all valid sign choices averaged, and h the coefficient vector such that the weighted sum of D(F) equals h dot F for any input on that mask.

* Report the isolated beam gain sum[w D(w)] / sum[w²] on usable samples, retaining both negative control terms and the positive final term. The response to independent equal-variance noise is proportional to the Euclidean norm of h. Compare the ideal S/N to a direct matched filter on all good samples. Include real noise and detrending separately through injections.
* Group by the distance of the longer / shorter period ratio to the nearest integer, in cycles of the short orbit. Use boundaries 0.01 and 0.05. In a separate synthetic test set the longer period to the nearest integer multiple (at least two) plus 0, 0.002, 0.01, 0.05 or 0.25 short periods. Preserve its phase at BKJD 400, recalculate the orbital scale and keep the original sampling mask. Recalculate both the beam and D. This isolates commensurability and finite sampling without changing real observations or proposing new periods for these systems.
* Check the exact algebra of the contrast, the effect of interpolation and the nine-point exposure approximation. Report cases with no measurable response separately.

## Representative injection sample

Among directions passing the survey's early coverage thresholds (12 episodes, four quarters and 12 squared weights), take one direction per host with smallest SHA-256 of the UTF-8 string `relay-audit-v1|KIC|source KOI|receiver KOI`. From those hosts take the 96 smallest SHA-256 values of `relay-audit-v1|KIC`, or all if fewer. KIC is decimal without leading zeroes, and KOI identifiers are the exact catalogue strings. Only coverage and identifiers determine inclusion. Use this same subset for the synthetic period test. Missing data or other unusable cases are reported without replacement.

Inject positive flux into the recorded PDC-SAP series before running the one-day median, scatter normalization, clipping, interpolation, quarter sums and all 9,999 rotations again. Flux at full visibility is a fixed fraction of the median good quarter flux. Test 30, 100, 300 and 1,000 ppm with the survey's nominal two-degree beam. Compare the highest and lowest quarters of the host sample by median relative noise and by background-to-aperture flux ratio (SAP_BKG / SAP_FLUX). These comparisons are descriptive. Variability, blending and background can covary with brightness.

Use a separate amplitude for geometry stress tests. Multiply the median within-quarter robust relative noise by six times the norm of h divided by the sum of usable squared weights. This would give S/N six under independent uniform noise if only the direct beam contributed to the signal. Keep the same amplitude for all alternatives at a given star, including the nominal comparison. Keep the **search template fixed** even if the injected geometry changes.

1. Change the beam half-angle to 0.5°, 1° or 4°. Check the opposite directed beam.
2. Flip the receiver's impact sign, change its impact by 0.15 stellar radii while keeping it transiting, or rotate its sky node by +2° or −2°.
3. Shift the receiver's clock by 10 or 30 minutes, ramp the offset from zero to 30 minutes across the early mission, or impose a 30-minute sinusoidal timing excursion with 150-day period. Test a separate finite light-time correction for both orbits relative to their arrival-time transit anchors.
4. Keep a reproducible random quarter of complete beam episodes, with four independent draws. Group on the unmasked grid using the survey's six-hour episode boundary.
5. Check no injection and a sum of independent single-orbit cosines as negative controls. Check the original beam with a denser sub-exposure grid.

Report paired changes in standardized score, retained beam response and the proportion satisfying the survey's positive contrast, positive direct sum, four positive quarters and one-sided rank at most 0.005 in this half. This is a conditional sensitivity benchmark on real early noise. It does not measure the probability of winning the ten-host selection, later validation or the incidence of such emitters. No off-target source inference is possible from injected light in a one-dimensional flux series.
