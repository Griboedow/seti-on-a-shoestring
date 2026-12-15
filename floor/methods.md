# Differential means

Require clean unsaturated W2 frames, measured error, positive frame quality, profile-fit χ² ≤5 and a positional match within 1.5″. Correct the binary's proper motion. Average overlapping frames within a scan. Fit a separate mean, sine and cosine per visit using the [binary clock](../epoch/fits.csv), ≥8 scans and a maximum phase gap of 0.4. Use this same nuisance fit on controls.

For each early campaign and later visit divide the target's late/early mean ratio by the median of those ratios among neighbours. Use the median corrected flux across ≥10 later visits. Compare the inferred loss with zero and with the measured early semiamplitude. Repeat leaving out each reference star as a placebo. Compare spring and autumn visits, and nearby subsets in magnitude and colour.

The [flagged source](../magnetic/neighbours.csv) 9.5″ away in 2010 could contribute. Estimate a static neighbour's contribution with a 6.4″ FWHM Gaussian profile overlap. Also test complete capture of its catalogued W2 light. The primary fit leaves it uncorrected.

For uncertainty, sample each early fit covariance inflated for residuals. Resample calibration stars together across all visits, draw later means at their fit errors and resample annual pairs, retaining the final spring. The resulting 95% ranges omit absolute calibration errors, colour-dependent shifts and model uncertainty.
