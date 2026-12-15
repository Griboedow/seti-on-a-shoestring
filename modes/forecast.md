# Can four pulsations predict two stars' relative velocity?

[Davies et al.](https://doi.org/10.1093/mnrasl/slu143) derived the Doppler scaling of pulsation spacings. [Guillochon](https://arxiv.org/abs/2610.31860) searched for messages in pulse timing residuals. [Regular spacings within stars](https://doi.org/10.3847/1538-4357/aea60c) have natural causes. Here a shared irregular sequence of **period differences** across unrelated stars must predict a signed, independently measured velocity difference. Equal ratios alone have no Doppler information.

## Selection before spectroscopy

Use the [Hey & Aerts](https://arxiv.org/abs/2405.01539) [Zenodo release](https://doi.org/10.5281/zenodo.12578015), TESS sectors 1–26. Take all targets with four usable peaks in the combination-cleaned file. In descending amplitude, keep distinct peaks at 5–22 cycles/day separated by at least 2/T, with T = 24 days times the number of distinct classified sectors (one if unknown). Test every quartet from the first five. Sort its periods in seconds, set S = P4 − P1 and x = (P2 − P1, P3 − P1)/S. Require all gaps ≥ 0.03 S and largest ≥ 1.5 times smallest. Ignore sky neighbours within 5°.

Use the [isolated sinusoid approximation](https://arxiv.org/abs/0801.0683) for planning. Set σf = max(0.01, √3 A_min / (3π A)) / T, where A_min is the faintest positive amplitude in the full uncleaned list for the star. The assumed ≳3 amplitude errors at detection and the floor are sensitivity scenarios. They cannot establish real errors in crowded spectra. Propagate σP = 86400 σf / f² and independent errors through S and x, including the shared endpoints. Require c σS / S ≤ 15 km/s and c σP / S ≤ 30 km/s for each interior mode.

**Stop before RV** if fewer than 500 distinct stars qualify, or if fewer than half of 10,000 synthetic pairs pass the numerical match below at a true +100 km/s. Draw uniformly among qualifying stars, use each one's most precise quartet, add independent Gaussian period noise to both copies and test their shape and scale (seed 281901). This is conditional on the modes being present and selected. Repeat descriptively with twice the noise. Also stop if no pair matches.

## Match and reserve

For A and B in increasing source ID, use the summed shape covariance and require χ²(xA − xB) ≤ 5.99. Predict vA − vB = c ln(SA/SB), positive for greater recession of A. Require an absolute prediction of 40–300 km/s and at least four propagated standard errors from zero. Keep the lowest shape χ² per pair. Freeze all matches before retrieving any velocities. There is no subsequent scale adjustment.

If viable, lock the exact velocity quality cuts and retrieval before opening the reserve. Require agreement within two combined errors and disagreement with zero and reversed correction. Test the best agreement over **all** nominated pairs against permuting whole RV records among comparable stars. Also require an extra aligned mode from ranks 6–10 and persistence in independent [later TESS sectors](https://archive.stsci.edu/hlsp/qlp). Check for aliases, blends, common clusters, harmonic combinations and binary motion. A surviving coincidence would warrant further observations.
