# Can the missing central pixel be predicted well enough?

The [first plan](plan.md) fails on the pair. Frame 63976a065 has a static
bad pixel 0.19 pixel from the star, recorded as NaN. At 3.5 pixels only
seven images covering six scans survive the off-center correction. We
have seen the other sums and know the profile-fit changes. They stay in
the report. This follow-up tests whether **different ways of losing the
center** give similar answers on withheld stars and the target. It does
not restore the information in a missing sample.

[IRSA](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec3_3.html#masks)
warns against replacing missing source pixels from local background.
We use other stars, following the [earlier omission calibration](../detector/missing_plan.md),
the [empirical PSF principle](https://doi.org/10.1086/316632) and
the literature search in the first plan. We keep the original mask.
The target and all bright comparison stars are excluded from training.

* Primary at 3.5 pixels. Use calibrator images that passed the earlier
  off-center correction to learn native pixel fractions of the total
  corrected aperture count. Use only visible samples. Predict missing
  fractions by the median of 25 nearest native pixels in offset (dx,dy),
  then multiply by the fractional aperture weight. Do not assign negative
  losses. Reject predicted missing fraction above 30%, saturation, <100
  sky pixels or nonpositive sums. Divide surviving counts by one minus
  predicted loss. Check the original strict and corrected selections,
  2 and 5 pixels, and an alternative neighborhood including detector
  coordinates scaled to 0.3 offset pixel per 1024 detector pixels.
* Independently impose each target mask on the earlier accepted **bright
  held-out** images, retaining their own existing defects. Compare against
  the new estimator without the extra holes. For 63976a065 report separately
  controls whose nearest pixel lies within 0.35 pixels. Require ≥20 such
  cases and 90th percentile absolute error ≤1.5% for a quantitative
  central-pixel claim. Also report the full set and each other pattern.
  These repeated masks share images. This evaluates the added loss alone.
* Apply the same frame and surface calibration, contrasts, pipeline and
  sensitivity comparisons as in the original plan. Require the previous
  coverage and comparison rules, central-pixel validation and consistent
  signs for both neighborhoods to support a residual. Masked reconstructions
  are conditional. With insufficient controls give only descriptive changes.
