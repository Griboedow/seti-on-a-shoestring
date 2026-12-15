# Calibration plan for the interval detector

Use synthetic quiet-window contrasts only. Generate 2,048 independent series of 640 rotations for each of five noise models. Include time reversals of the fifth model as a paired direction check. There are no transmitted symbols. For each case and zero-based trial, seed PCG64 from the first eight SHA-256 bytes of `interval-null-v1/{case}/{index:04d}` interpreted as a big-endian unsigned integer.

Start each series with independent standard normal noise.

| Case | Transformation |
|---|---|
| `white` | Keep the original samples. |
| `ar85` | Start at the original first value. Use stationary AR(1) with coefficient 0.85 and innovation variance 1 − 0.85². |
| `period3` | Add the repeating profile (−1, −0.25, 1.25) scaled to unit RMS. Draw a uniform initial phase from 0, 1 and 2. |
| `bursts` | Start a high-variance interval independently with probability 0.006 per rotation. Multiply the noise standard deviation by 10 during the next eight samples including the start. Overlaps keep a factor of 10. |
| `tails` | Independently start a positive impulse of height 8 with probability 0.02 per rotation. Add the sum of causal exponential tails with e-folding time three rotations. Run the impulse process for 64 extra samples before the reported interval. |
| `reversed` | Read each complete `tails` series in reverse order, keeping the paired noise. |

Use the [shared detector](../search/model.py) at its final default amplitude, chosen separately on artificial trials. Pass the original series to the shared preprocessing. Score the central 28 samples of each 32-rotation block after median and MAD normalization and clipping to ±3. Apply the exact two-sided signed-rank test to the resulting 20 contrasts. Repeat for the 3/4-rotation timing control alongside the primary 2/5 timing.

For each timing and background report counts with p ≤ 0.01 and p ≤ 0.025/127, 95% Wilson intervals and the sign of the standardized score. These counts concern the rank test alone, before any extra candidate screen. Test for excess using upper binomial tails at the two nominal probabilities, with Bonferroni correction across the 20 comparisons for the five original backgrounds. Flag an excess at adjusted p ≤ 0.05. Reversals verify sign changes and two-sided rank invariance. They provide no independent trials. Record any differences. The rare cutoff has only about 0.40 expected hits per background under continuous uniform p-values, so this check can reveal large distortions but has limited sensitivity to modest inflation.
