# Scan test

Use the [WISE four-band release](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_2a.html) and [measured zero points](../magnetic/calibration_four.csv). The optical pool has catalogue means available. The split holds back **individual W4 fluxes**. The first request returns all four quality flags. Only W2 and W3 flags enter selection.

Keep the closest match within 1.5″ after proper motion. Require positive frame quality, no contamination, scattered moonlight, saturation or moving-object flags in the relevant bands, profile χ² ≤5 and positive uncertainties. Average each scan by inverse variance. Split visits at ten days. Keep signed fluxes. Add 1% of the median flux per scan in quadrature.

For W2 and W3 fluxes x, y and trial slope r, minimize Σ(y − rx − b)²/(σy² + r²σx²) over intercept b. Project each point onto that line using both uncertainties. The resulting W2 changes times the [band-integrated](spectra.py) W4/W2 ratio predict W4. Repeat for stellar temperatures 3,500, 4,500 and 6,000 K. A physical area history also needs nonnegative steady light. Check this for survivors.

Compare the best cool slope against the best hot slope, zero and infinity. Keep the 12 highest minimum gains, including weak fits as diagnostics. Only positive gains qualify. Controls are drawn from the remainder (seed 20261215). On W4 subtract a weighted mean residual per model. Compare the smaller of the two gains with 16,383 joint permutations of the two forecasts across scans. This assumes exchangeable ordering and can fail for time-dependent noise.

For each control add a random-phase, 7.44-hour sinusoid plus an equal constant (1%, 3% or 6% of median W2, 600 or 1,000 K). Keep sampling and errors fixed. Refit and compare with the original 12th-place threshold and zero. Count missing W4 coverage against recovery.
