# Does an ordinary orbital wave predict the 24 September 2015 changes?

[Winters et al., §4.2.1](https://arxiv.org/abs/2004.11225) reported a double
wave in MEarth data. [O’Brien et al.](https://arxiv.org/abs/2607.11320)
identified the white dwarf. We searched Crossref and checked [annual optical
fits](../../redlight/findings.md), [later W2 harmonics](../../five/remnant/findings.md)
and [the close pairs](../../outside/coincide/findings.md). We already know
the 0.48%, 1.00% and 1.37% declines and the previous agreement counts.
This retrospective forecast asks whether other nights predict these declines
at the sampled phases, and how unusual any residual is. No new detection claim.

## Optical

* Use the [MEarth DR11](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt)
  2015 differential magnitudes, existing redlight cuts and BJD TDB. Exclude
  the **entire** night floor(BJD − 0.25) containing both scans from training,
  controls and tuning, for both telescopes. Measure the same difference of
  medians in the [20 selected exposures](../../outside/coincide/optical.csv)
  in percent log flux (positive for brightening).
* Fit each telescope separately. Predict with both sine and cosine at the
  [spectroscopic frequency](../../epoch/fits.csv) and twice that frequency.
  Remove a separate constant per night × segment × instrument version ×
  meridian side by weighted centering. Floor log-flux errors at 0.002.
  Use orbit alone as primary. Check observing terms alone and with the
  orbit (airmass, survey common mode, FWHM and frame zero point). Compare
  predictions with zero change and with the observed changes. Do not fit
  a baseline or detrend the target night.
* For each other 2015 night try every accepted exposure time from either
  instrument as the first center and the same 3.148 h lag as on the
  selected night. Use ±15 min, ≥2 points in each bin per telescope, same
  configuration within a telescope. Select one pair by most supported
  telescopes, then largest total count capped at four per bin, then earliest.
  Predict each by leaving that night out as well. Report paired-night
  average residuals to preserve common observing effects, and individual
  results. Report support, sign accuracy and median absolute errors.

## W2 and decision

* Use [289 later scans](../../floor/target.csv) and withhold the entire
  [visit](../../five/remnant/scales.csv) containing the two scans. Predict
  their difference from the same two harmonics, separate visit constants,
  formal inverse log-variance weights. Check the [field median correction](../../five/remnant/calibration_plan.md).
  Leave each other visit out in turn. Use pairs separated by the selected
  lag ±15 min within that visit, weighting visits equally.
* For both bands, compare the selected absolute prediction error with
  the 95th percentile of held-out absolute errors. A coherent unexplained
  change requires both optical residuals and W2 residual of the same sign,
  paired optical mean and W2 beyond both thresholds, ≥10 paired control
  nights and ≥10 control visits, persisting with nuisance and field corrections.
  With fewer units give descriptive comparisons only. Evaluate sensitivity
  by subtracting 0, 1, 3 and 5 log percentage points from the held-out
  contrasts and counting negative threshold crossings separately per band.
* Estimate training uncertainty by resampling whole nights jointly across
  telescopes and whole W2 visits, with 1,000 draws including a random
  [spectroscopic orbit](../../epoch/rv.csv.gz) per draw. Check orbit scatter
  separately. Training intervals exclude measurement scatter on the target
  night. Controls overlap in training and are not discovery probabilities.
