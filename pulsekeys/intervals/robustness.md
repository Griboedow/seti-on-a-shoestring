# Directional noise diagnostic before scoring the archive

The [planned noise calibration](controls/plan.md) produced 112 nominal hits at p ≤ 0.01 in 2,048 series with one-sided exponential interference tails. This exceeds the nominal 20.48. Such noise violates the time-reversal assumption. The 3/4 control by itself can miss this problem. Keep the primary analysis and thresholds unchanged and treat any flags as conditional.

Before calculating a score on any telescope series, add a descriptive check. Subtract the mean of the immediate neighbors from every contrast. The symmetric difference suppresses a smooth tail, treats both time directions equally and leaves the original sign at an isolated event. Since the scored positions have two guard rotations at either end of each block, no wraparound or neighboring block enters. Apply the same 2/5 test to this new series. Report agreement with the primary result without generating additional candidates.

We explored neighbor weights 0, 0.25, 0.4 and 0.5 on the first 512 synthetic trials of the original calibration. At p ≤ 0.01 the tail model gave 19, 42, 15 and 5 flags. For 1.5-scale insertions into the white backgrounds with event generator seed 42 the corresponding numbers were 423, 371, 314 and 239. We selected 0.5 for the diagnostic. It sacrifices power.

For a separate simulation use the same five noise models at fresh indices 2048 to 4095. Evaluate the original and differenced 2/5 statistic at both nominal cutoffs and report the full table. Report the measured pre-pulse comparison as well. A small secondary p cannot rescue a failed primary result. Noise calibrations do not establish that these models describe the telescope.
