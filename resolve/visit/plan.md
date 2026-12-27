# Does direct W2 photometry recover the unusual September 2015 contrast?

The [MEarth coincidence](../../outside/coincide/findings.md) and
[within-visit test](../night/reversal_plan.md) used profile-fit photometry.
The measured change was lower than the forecast from the other
nine, by 4.33 log points in the difference or 6.67 after field correction.
Scan 63961b contributes 1.52 points of that correction. All these results
are known. We checked Crossref for LHS 1817, [the binary literature](https://arxiv.org/abs/2004.11225),
[NEOWISE image cautions](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec3_2.html),
[mask definitions](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef),
the [2010 direct sums](../detector/plan.md) and earlier [wing analysis](../../wings/findings.md).
We tested archive access without inspecting pixels. The new prediction is
that a real large deficit relative to the other 2015 phases should survive
a different measurement of the same images. No independent detector is implied.

* Take the [W2 frames](../../phase/neowise.csv) corresponding to all eleven
  accepted [2015 visit 5 scans](../../five/remnant/scales.csv). Use both
  frames in duplicate scans, average accepted fluxes per scan. Use the
  [frozen field](../../wings/stars.csv) and [aperture code](../detector/extract.py)
  at fixed WCS positions, propagating target motion and parallax. Use the
  NEOWISE profile-fit mask bits (decimal 1504706175) plus bit 26 and
  nonfinite pixels. Reject any saturation (bits 10–18) in the aperture.
* Show strict, unmodified sums. Use [calibrated off-center omissions](../detector/missing_plan.md)
  as primary for coverage, retaining the 1.5-pixel core veto, maximum 5%
  predicted loss and ≥100 sky samples at 8–12 pixels. Impose actual holes
  on clean bright controls. For corrected claims require ≥20 nonzero-loss
  checks with absolute reconstruction error below 1.5% at the 90th
  percentile, unless no corrections are needed. Primary radius 3.5 pixels.
  Repeat at 2 and 5 pixels. Inspect stamps for contamination.
* Reuse the [detector calibration](../detector/model.py) on other stars
  (9–11.5 mag). Primary correction uses frame intercepts and the detector
  surface. Check frame-only and raw sums, duplicates, individual calibration
  shifts and comparison with pipeline relative fluxes.
* Omit 63976a and 63980a together and predict their difference in 100 ln(flux)
  from the other scans as [before](../night/reversal_plan.md), using the
  original W2 log weights for the target to isolate extraction effects.
  Require both selected scans, ≥7 remaining and weighted condition ≤10.
  Compare profile fits on identical retained scans. Show the sign of the
  first cosine, the residual and the influence of 63961b. Apply the same
  method to held-out 7–9 mag stars on available matching scans with the
  same weights. Also compare the pair alone. Require a negative pair
  and residual for both 2 and 3.5 pixels and a primary residual more
  negative than 95% of ≥10 eligible held-out stars to flag a repeat.
* Inject a decrement in the second scan of held-out stars corresponding
  to 0, 1.4, 4.33 and 6.67 log points relative to their median, using
  the pixel-integrated 2.3-pixel FWHM template from the 2010 analysis.
  Report recovery below the fifth percentile of unmodified pair and residual
  controls separately. Report shortfalls and sensitivity if support fails.
