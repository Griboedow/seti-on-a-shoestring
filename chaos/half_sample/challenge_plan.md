# Follow-up after two ordinary waveforms passed

The first [test counts](test_counts.csv) are known. With half-sample mixing, a discriminant trained against symmetric noise accepted 135 negative exponential and 101 causal shot-noise trials through both gates. This follow-up is a response to that failure. It uses new simulations on the same backgrounds. It is not independent sky validation.

The [original plan](protocol.md) and its references apply. Keep all measurements, features, coverage, lag and pair gates. Train a separate classifier on the same two pilot backgrounds with seeds 667103 and 815728, each at one input rms. Include all six original classes, including both asymmetric noise controls. A broad measure of time asymmetry cannot distinguish a particular source law. Test a more restrictive prediction: **the vector of 14 third moments must lie closer to the tent class than to every competing class** at the calibrated amplitude. Use the pooled within-class covariance plus one quarter of its diagonal as a common distance metric. Compare squared Mahalanobis distances to the six class means on each validation scan. Require a positive distance advantage over every rival on both targets and a nonpositive advantage on both comparisons. No cut optimization. Compute the original pair decision separately.

Freeze the fitted classifier and the source hashes before tests with seed 296703. In each extension field, test all six original models at one rms plus tent at half and double rms. Include three fresh challenges at one rms, never used for training:

- reverse the order of samples in the pre-copy tent reference,
- independent negative gamma noise with shape four and unit scale,
- shot noise with event probability 1/6 and an eight-tap decay of 0.75 per sample.

Repeat the original classifier on these exact measurements as a baseline. No adjustment of decision boundaries using these trials. A failure at a new amplitude or decay time is a scope limitation. Distinguishing the specified reference from these few controls cannot identify deterministic chaos in general.
