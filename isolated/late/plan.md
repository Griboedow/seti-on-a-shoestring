# Can the fixed 63.35392572-day prediction survive a low-background exposure?

27 December 2026, 12:52 UTC. **Independent late-sector validation of an ordinary eclipse prediction.** No sector 87–98 photometry at this position has been opened for this test. Only the schedule and detector geometry have been inspected.

## Previous work

TIC 375033106, Gaia DR3/DR4 5480059965377428096, 2MASS J06370411−6048259, at 99.267143°, −60.807171°. We checked the [prior searches and literature](../repeat/plan.md), [southern follow-up](../south/plan.md), [catalog aliases](../sky/names.csv), [nearby stars](../sky/tic.csv) and [project exclusions](../../SKIPPED.md). The earlier checks include [Prša et al.](https://doi.org/10.3847/1538-4365/ac324a), the [live TESS EB table](https://tessebs.villanova.edu/375033106), VSX and Skydex. Catalog incompleteness precludes any novelty claim. TIC 375033107 lies only 13″ away. The [resolved Gaia test](../sky/blends.csv) found it stable near the sector 7 dip. The [blind 67-day prediction](../repeat/locked.csv) failed. The [constrained 63-day prediction](../south/prediction.md) worked in sectors 61 and 65, but [sector 65's sky changed strongly](../south/events.csv). The open question is whether a different exposure with a low, stable background contains the expected deficit closer to this star than its neighbor.

## Locked prediction

Use only the [positive clock](../south/locked.csv) with BJD TDB minus 2457000 equal to 1507.059724 + 63.35392571956558 times the integer cycle. Use a fixed ±2 h box. No period, phase, duration or lag search. The [MIT schedule](https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv) and tess-point 0.9.5.post1 give these opportunities in sectors 87–98.

| Cycle | Predicted midpoint | Sector | Camera / CCD |
|---:|---:|---:|---|
| 35 | 3724.447124185 | 89 | 4 / 2 |
| 36 | 3787.801049904 | 91 | off chip |
| 39 | 3977.862827063 | 97 | 4 / 4 |
| 40 | 4041.216752783 | 98 | 4 / 1 |

Use each on-chip [MAST TESScut](https://mast.stsci.edu/tesscut/) 13 × 13 sector. Check archive and detector availability separately. Recompute target BJD with TIME minus TIMECORR and the [spacecraft trajectory](../../footprints/vectors.csv). Require quality zero and valid central and sky pixels. Require ≥36 usable samples in each of the box and the 4–12 h flanks on either side.

## Strict low-background test

* Subtract a sector median image and then a sky plane using pixels at radius 3–5.9 pixels. Repeat using a scalar median sky. Measure losses in 1.5- and 2-pixel apertures. Require the central mean to be below **each** flank by ≥5 noise units in all four tests. Use the larger of the robust scatter in the centered flanks and the typical propagated single-exposure error, multiplied by the standard factor for the difference of two sample means. This score alone cannot calibrate time-correlated noise.
* Compare to all supported control boxes at nonzero integer multiples of six hours within the sector, excluding centers within 24 hours of the prediction. Require ≥40 controls, and at most 1% at least as strong on the weakest score. Mark the sky low and stable only when the median raw annular level inside the box is no higher than its sector control median and the absolute difference from the mean of the two flank medians is no larger than the 75th percentile of that diagnostic in controls. Report both quantities in counts per second per pixel.
* Compare the mean of the two flank images to the central mean in both reductions. Require a positive-weight loss centroid within radius 2.4 pixels closer to the target than TIC 375033107, and ≤0.45 pixel from the target in each reduction. Require the plane-corrected 2-pixel loss to be 0.4–1.6 times the prediction from the Gaia loss, color and a Gaussian width of 0.9 pixel. Test an injected four-hour loss at this depth on control epochs and compare to no injection.
* One clean timed and localized match supports replication. A high-background match is reported separately. A failure at low sensitivity leaves the question open. A blend can survive the centroid test. Do not infer the physical orbital period or a new type of object.
