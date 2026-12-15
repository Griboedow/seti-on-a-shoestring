# Image subtraction

Align integer detector origins. Require ≥4 good exposures per side within 3.5 hours. Subtract their combined pixel median. Fit a tilted background, template scale and two image derivatives between radii 3 and 9.5 pixels, with inverse variance weights and three rounds of fitting and clipping.

Sum residuals within 2 pixels. Compare against both flank medians using the larger of temporal scatter and propagated uncertainty including the fit covariance, inflated for the shorter flank. Shared template noise and detector correlations limit the interpretation of these scores. The control windows provide an empirical check.

Inject a Gaussian of width 0.9 pixels into the central image at 1, 5 and 20 times the forecast total flux. Count only crossings from below threshold. No extra shot noise. Run `windows.py`, then `subtract.py` after the [initial reduction](methods.md).

**Check before validation.** If the target dominates the reference wings, a scale fit can absorb a real brightening. A [synthetic example](test_subtract.py) demonstrates complete cancellation. Repeat with a tilted sky alone and report paired counts from both reductions. The sky-only test can be affected by pointing changes. A Gaussian injection cannot validate the response to real wings. Require injection of the local pixel response before interpreting a deficit.

Six stars contribute two events each. Before scoring the extra windows, also specify a check retaining only the highest-ranked usable pair per star, or per integer day of spacecraft time, within each subset. These checks use the same data.
