# Follow-up on a published correction to J1812

After finishing the primary comparison we found [cenobyte's December 24 correction](https://github.com/macrogrants/skydex/blob/f205d7195f75d4dc7d2f4ef040277e73ab3c698f/findings/followups/j1812-1926-decade-opaque-occultation/mid-infrared-fade-and-2011-dip.md). It uses NEOWISE image differences to show a real fade. The previously reported flat W1 came from four visits ending in 2017, before the fade. PS1 also caught a 2011 dip. The correction reports the approximate 2018–19 colors, the fade and broad recovery, a blend of six neighbors and the [SPICY](https://doi.org/10.3847/1538-4365/abe465) young-star classification. It cautions that the measurements have not been independently checked by an astronomer. We inspected headers and dates of the added tables and the authors' verification code. We have not examined their individual fluxes. There is no claim of a blind discovery.

## Optical audit

Recompute the original J1812 close-pair predictions after excluding all 2011 PS1 points. Use the correction's 2018 r stack for the deep anchor. Compare removing 2011 alone and using the stack alone. Repeat the two-error shared-baseline check with no time allowance and an extra 0.02 and 0.05 mag. The original measurements remain visible in the report.

## Independent infrared forecast

The new [difference photometry](https://github.com/macrogrants/skydex/blob/f205d7195f75d4dc7d2f4ef040277e73ab3c698f/findings/followups/j1812-1926-decade-opaque-occultation/code/mid-infrared-fade-and-2011-dip/neowise.csv) allows a test without the uncertain absolute flux or constant blend. For each band set H to the unweighted mean of the five matching visits in 2015–17 and L to the three matching visits in 2018–19. Predict W2 in the two matching late visits, 2022 and 2023.5, from W1. Freeze that numerical prediction before reading the late W2 values.

Let D be the fraction of a star's direct light lost. If the high state is clear, the normalized recovery R = (F − L)/(H − L) = 1 − D/D_low. For the same mask on both stellar profiles at any one time, |D₁−D₂| ≤ δ where δ is half the integrated absolute difference of normalized intensities. Take the largest δ from the J1812 grid of Spitzer 3.6 and 4.5 μm quadratic profiles. If D_low ≥ c in both bands, then

    |R₁−R₂| ≤ δ (1/c + 1/c²).

Use c = 0.9 and repeat with 0.5. Assume observations labeled with the same half-year sample the same masks. The two cameras share the mission and the reduction. A variable dust component or residual contamination can violate the assumptions.

Report both residuals in difference flux units. Estimate each uncertainty by propagation of independent tabulated errors through the linear prediction at the observed anchor means. Account for the common uncertainties of both anchors across the two forecasts. Show a simultaneous two-sided 95% Gaussian comparison with a Bonferroni correction for two visits and the geometric tolerance added. Simulate 16,384 draws of noisy anchors and late points to check sensitivity to a 25% or 50% difference in recovery. If the anchor contrast is weak or often changes sign, report the limitation. This is a noise diagnostic on processed data. Shared reference subtraction and calibration errors are unmodeled.
