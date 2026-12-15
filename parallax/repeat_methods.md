# Image subtraction

Align integer detector origins. Require ≥4 good exposures per side within 3.5 hours. Subtract their combined pixel median. Fit a tilted background, template scale and two image derivatives between radii 3 and 9.5 pixels, with inverse variance weights and three rounds of fitting and clipping.

Sum residuals within 2 pixels. Compare against both flank medians using the larger of temporal scatter and propagated uncertainty including the fit covariance, inflated for the shorter flank. Shared template noise and detector correlations limit the interpretation of these scores. The control windows provide an empirical check.

Inject a Gaussian of width 0.9 pixels into the central image at 1, 5 and 20 times the forecast total flux. Count only crossings from below threshold. No extra shot noise. Run `windows.py`, then `subtract.py` after the [initial reduction](methods.md).
