# Did the weak W2 wave reverse during this visit?

This is a post hoc question prompted by the [first forecast](plan.md).
We know the selected two W2 scans fell by 1.38 log points whereas
the other visits predict a rise of 1.45. Full-visit [harmonics](../../five/remnant/findings.md)
and 2015 MEarth data have been analyzed before. We reviewed the Crossref
searches, [Winters et al.](https://arxiv.org/abs/2004.11225),
[NEOWISE calibration](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec4_2d.html)
and [clock comparisons](../../pair/clock/findings.md). The new test removes
both W2 points from their visit and the corresponding optical bins from
their night. Can the remaining data predict the sign and amplitude of the
contrasts? A reversed first cosine means an inverted projection, not an
established shift of the peak by half an orbit.

* Fit the remaining nine W2 scans of visit 5 to a weighted constant and
  both sine and cosine at the orbital frequency and twice it, in 100 ln(flux).
  Set zero at the [2010 W2 maximum](../../epoch/fits.csv) using the joint
  circular orbit. Require ≥7 distinct training scans, full rank and weighted
  design condition number ≤10. Compare the projected first cosine to
  +0.6 and −0.6 log points and predict the two omitted measurements'
  difference. Repeat with the field correction. Compare the full contrast
  with the value implied by changing only the first cosine in the
  out-of-visit template from +0.6 to −0.6.
* Apply the same within-visit deletion to every W2 comparison pair in
  [the forecast table](forecasts.csv), weighting visits equally. Report
  held-out sign accuracy, error spread and formal error calibration.
  Require the selected contrast and projection to be negative by more
  than two formal standard errors each, with both signs stable after
  field correction and across 95% of converged spectroscopic draws, for
  evidence of a reversal in the remaining data. Also report the formal
  uncertainty of a new pair including scan noise. Quantify conditional
  sensitivity with 10,000 independent Gaussian scan-noise realizations
  at the actual nine timestamps using the out-of-visit template with
  first cosine fixed at +0.6 or −0.6. Report the fractions giving either
  a negative fitted projection or both two-error cuts. Noise independence
  and a fixed template are optimistic assumptions.
* For each optical telescope fit the same five terms only to data from
  that night in the same configuration as the two windows, excluding all
  samples in the two windows. Apply the same support and condition rule
  and give no forecast where it fails. No change to the original results.
