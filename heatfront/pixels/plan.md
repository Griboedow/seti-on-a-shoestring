# Can flares predict the orbital image beyond its centroid?

I searched the mission [handbook, §7.6](https://archive.stsci.edu/missions/tess/doc/TESS_Instrument_Handbook_v0.1.pdf#page=49), prior OpenAlex and arXiv results on [Kepler pixel color](https://doi.org/10.3847/1538-3881/abd31c), and repository analyses of [image motion](../../sync/findings.md), [spatial templates](../../aperture/findings.md) and [neighboring light](../quadrature/blend_plan.md). A shift between harmonics is already known. The test here predicts **image shapes and exterior light** from that shift. We have seen the TESS aperture sums, masks and centroids of LHS 1817. We have not accessed its target pixel files. The archive is intermittently unavailable. Use all accessible sectors 19, 20, 59, 60 and 73.

In each sector let D be the image of the orbital second cosine and F the pooled image of excess flare light. Normalize both by their own response inside the pipeline aperture. Write c, s for the images of fundamental cosine and sine, and C, S for the aperture sums. Let

~~~text
P = (C c + S s)/(C² + S²)
H = (C s − S c)/(C² + S²).
~~~

If different spectra change the normalized image along one fixed spatial pattern, we expect

~~~text
P − D = a (F − D)
    H = b (F − D).
~~~

Freeze a and b from the prior **centroids alone**, using the projection on the signed camera axis. The numerators are the [fundamental minus second cosine](../flares/axes.csv) and [quadrature](../quadrature/quadratures.csv). The denominator is the [pooled flare minus second cosine](../flares/later_axes.csv). No pixel shape or outside-aperture measurement enters the coefficients. Any mechanism confined to one such image pattern could pass, including changes in position, color or a blend.

* Verify aperture sums against the archived light curves. Fit the same harmonics and pointing terms in two-day blocks with the [existing cuts](../quadrature/measure.py), widening event exclusions to 60 minutes to separate flare light. Estimate F using the [same linear baseline and pooled excess](../flares/positions.py). Repeat the original 30-minute exclusion as a check. Pixel intensities are in detector coordinates. Compare their implied centroids to the pointing-corrected predictions.
* Divide usable blocks into odd and even groups. Use D from one group to predict images of the other using its own P, H and D. Reverse groups and combine the two comparisons. This avoids shared subtraction noise in the two copies of D. Use a single pooled F from the non-overlapping flare samples. Report sensitivity to folds and pooled results.
* Inside the aperture project out the constant, column and row vectors. This removes direct information from the summed light and its two first moments. Check all usable exterior pixels separately after projecting out a tilted sky. Use equal pixel weights. For both differences report the fraction of squared residual removed compared with predicting zero, pooled and per sector. Count P as supported only if the residual decreases in **every** available sector inside the aperture, with at least three sectors. H and the exterior are secondary checks. These are predictive checks of shape. The data are new reductions of the same observations and correlated detector noise can survive.
* Estimate sensitivity by resampling two-day blocks within folds. Also simulate zero and predicted differences by adding the corresponding templates to zero-centered resampling errors. Report uncertainty conditional on F and on the fixed centroid coefficients. A weak D or a noisy F can make this test inconclusive. Keep all usable sectors. Do not select pixels by phase or agreement.

## Implementation correction

The first calculation used samples up to 0.1 minute before the flare for its baseline. The [linked code](../flares/positions.py) cuts at five minutes. This was an implementation error, discovered while checking the pointing results. We have seen the first five scores. Restore the specified five-minute gap and verify directly against positions from the original function with pointing subtraction disabled. Keep the 0.1-minute version as a sensitivity check. The orbital regressions and the flare-independent prediction do not change.
