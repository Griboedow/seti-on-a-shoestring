# Does the weak W2 projection depend on damaged stellar cores?

The [catalog test](../../five/remnant/findings.md) found positive projections
in four season/time groups. [One 2015 visit](../visit/findings.md) revealed
a bad center in scan 63976a. That visit's pixels and all published scan
fluxes are known. Other image masks have not been opened for this test.
We searched Crossref for LHS 1817 and infrared variability and reviewed
[Winters et al.](https://arxiv.org/abs/2004.11225),
[IRSA's image cautions](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec3_2.html),
[bit definitions](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef),
[the 2010 aperture test](../detector/plan.md) and [the binary field
check](../../secondary/coeval.md). The new test removes damaged centers
from the full 2014–24 sample before refitting. This is retrospective.

* Recover the exact input frames for all [289 W2 scans](../../floor/target.csv)
  under the original [selection](../../floor/measure.py). Inspect IRSA
  single-exposure intensity and mask images at the [motion- and
  parallax-corrected](../../wings/shared.py) WCS position. A nonfinite
  intensity or NEOWISE profile-fit veto (1504706175) or bit 26 makes a
  pixel bad. Drop an entire scan if **any** input frame has such a pixel
  centered within 1.5 native pixels, the [earlier core veto](../detector/missing_plan.md).
  Also report nearest pixel only and radii 1 and 2, and repeat the primary
  test excluding the known 2015 visit. Drop unverified scans separately.
  No replacement of missing flux.
* Freeze the [joint orbit and combined 2010 phase](../../epoch/fits.csv),
  weighted visit constant and two harmonics, cosine divided by fitted mean,
  equal visit weights, visits 2–11 and 12–22 split by parity. Require ≥8
  scans, full rank, positive mean and condition ≤10 per visit, ≥3 visits
  per group. Report the weakest mean, perpendicular term and scan-median
  [field correction](../../five/remnant/scales.csv). Call the original
  four-sign result retained only with full group support and all means
  positive both raw and field-corrected. Repeat on the same visits without
  the mask, and check the [3,996 retained clock draws](../../epoch/rv.csv.gz).
  Do not transfer the old control rank to changed sampling.
* As a separate diagnostic for sparse data, pool all retained scans with
  a free constant per visit and common two-harmonic coefficients, in flux
  divided by each visit's retained weighted mean. Rescale errors too.
  Report all visits together and each cell, sign stability under
  single-visit omission and 2,000 whole-visit resamples stratified by cell.
  This shared-wave model differs from equal weighting of visit fits.
* On the original full designs, split each projection exactly into terms
  from kept and flagged scans, relative to the weighted mean of the kept
  scans in that visit. Report the four means after setting suspect fluxes
  to that mean, retaining the original weights. This bookkeeping cannot
  establish whether any individual catalog flux was biased.
* For sensitivity add a cosine of 0, 0.6, 1 or 2% of visit mean to the
  actual retained samples with independent random signs applied to each
  visit's deviations from its weighted mean (4,096 draws, seed 63976).
  Report frequency of four positive means for the supported visit estimator
  and pooled cells. Check second-harmonic leakage. The simulation tests
  sign recovery under visit symmetry, not significance or detector physics.
