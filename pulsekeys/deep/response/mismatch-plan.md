# Sensitivity to imperfect access to the pulsar key

This is a supplementary simulation after completing the [frozen study](protocol.md). The full all-pairs receiver recovered 548 of 616 half-scale injections with a shared key. The question is how much that recovery depends on the receiver observing the same four-pulse relation as a putative sender. [Dawson et al.](https://arxiv.org/abs/2201.05763) discuss disagreement between terrestrial pulsar measurements. We assume no specific physical error rate for a remote observer.

Reuse the 77 full records, offsets, bits and 0.5-scale perturbations of those same 616 linked trials. For each pulse quartet independently flip the planted response sign with probability 0.05, 0.125, 0.25 or 0.5. Use the same uniform draw at every probability for each quartet and the first eight SHA-256 bytes of `key-errors-v1/` plus the pulsar name as the big-endian PCG64 seed. Include zero error as a replay check. Keep training, gates, thresholds and both positive validation sections unchanged. Count individual passes and report per-source counts. No test on the unmodified observations is added.

The perturbation only changes the sign associated with a quartet. Timing disagreement, bursts of correlated errors and errors in the gate geometry are outside the model. The number of trials is not a count of independent pulsars.
