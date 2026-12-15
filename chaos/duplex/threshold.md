# How costly was level calibration?

The pooled estimate from the [timing experiment](timing.md) placed 41/41 later transitions near its clock, but the red threshold was only 0.028 V. Even the fit to early command times gave just 31/44 paired midpoint decisions correct. This motivates a **post hoc** diagnostic on the same record. Do not optimize the clock or level values on the later labels. Compare four fixed choices on exactly the pooled midpoints.

1. Retain the original thresholds.
2. Transfer the early midpoint of the panel whose own train of crossings gives the larger fitted concentration to both readouts. This assumes comparable gains, an assumption supported by the known labels in the first experiment. Recompute the same test with transferred threshold perturbed by ±10% of the stronger panel's level separation on the recipient alone.
3. Use a labeled calibration of low and high means on stable early samples from the first experiment. Keep the blind clock.
4. Calculate an oracle bound on the same unaltered smoothed midpoints. Minimize each panel's separate decision errors over every scalar threshold, including constants. Also count the size of the interval of perfect thresholds if present. No oracle threshold may be used for a reported receiver. Use the same trained thresholds at all 64 clock phases to check timing sensitivity and include every tie.

Test whether a shared unlabeled threshold gives ≥95% joint agreement at nominal transfer and ≥90% under both perturbations. All later outcomes and their time support are already known for the original reader. This illustration can isolate the failing step but provides no independent evidence of generalization or net information rate.
