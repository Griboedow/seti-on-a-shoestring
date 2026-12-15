# Prediction and checks

Split at MJD 57570. For each era order visits by time. Visits 1 and 2 go to opposite subsets, with order chosen by a seeded coin. Reverse that order for visits 3 and 4, repeating in blocks of four. Require two visits and 16 scans per subset per era. Use the original cuts and reject scans below five times their errors in either band.

Use log(W2/W1), subtracting the median population change separately for each subset. Fit mean and first two harmonics at the Gaia period separately in each era. Reject condition numbers above 8. Orient the first harmonic of the difference by the sign of the mean change. Rank by the weaker of the absolute mean and amplitude divided by their respective errors. Penalize departure from equal amplitude and mean by dividing by 1 + |amplitude / mean − 1|.

Require absolute mean and amplitude ≥0.025, ratio 0.5–1.5 and phase agreement within 0.10 cycles. On reserved visits compare the signed projection on the predicted phase with 4,095 independent whole-visit phase shifts. Require ≥2,048 usable shifts and one-sided rank × 12 ≤0.05. Check recovery by adding one-sided changes to 512 systems at phases chosen by seed. The shifted test concerns timing only.

Use natural logs and unweighted least squares. The working covariance propagates the larger of each scan variance and the residual mean square. These errors guide ranking only. Rank all valid training fits, including those below threshold. Test a control at a time against the original twelfth score and both population offsets. Add the cosine plus its mean to one era in log colour, conserving visit and noise estimates. Report recovery with and without the ranking cutoff.

Rebuild [early scans](../reversal/methods.md), run `prepare.py`, `model.py`, then `check.py --power`. Use `shifts.py` to cross-check the visit rotations against direct fits.
