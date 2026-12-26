# The latest possible clock can be the wrong clock

A failure surfaced immediately in the first two [sensitivity runs](plan.md). Simulated trains could pass the timing transfer yet miss the true period tolerance. For KIC 2444412 seed 0, period 4.19218516 d, the first half recovered 26 pulses at 30% duty but gave 4.19242895 d. The score for the same winning pulses increases as the period grows, right up to the edge of a 1.5-cadence window. This has a directional bias for an inserted pulse that always lands within half a cadence of a sample midpoint.

Before any new trials, we fix an estimator for that bias. Keep the early winning set and integer cycle labels. Represent each event by the exposure interval that could have contained the flash. This is a timing constraint in the spirit of [interval timing work in this project](../pulsekeys/intervals/recovery/README.md), applied to sparsely occupied unknown optical cycles in the archived detector corrections. The relevant [manual](https://archive.stsci.edu/kepler/manuals/archive_manual.pdf) records time at the cadence midpoint. This is receiver development after known simulation failures. It does not create sky candidates.

For a trial period P and integer cycle n, the allowed reference time is t_n − nP ± half a cadence. A common time exists exactly when every pair satisfies

    |(t_j − t_i) − (n_j − n_i) P| ≤ one cadence.

Use the midpoint of the intersection of those period intervals with the search range. Use the midpoint of the allowed reference times at that period. If two pulses have the same cycle label, the intersection is empty or the old fit was unqualified, retain the original result. No later time may influence this correction.

## Independent comparison

Use the same eligible stars and the same early and later noise backgrounds. Draw 32 new log-uniform periods per star (seeds 1000–1031). Use a 2% fully removed signal at 30% sweep occupancy. Compare the original and corrected frequency estimator on exactly the same pulses and the same later phase shifts. The prediction is **at least twice as many correct transfers** with the midpoint method, and absolute median period drift below half a cadence over 800 days for qualified predictions with the correction applied. Evaluate both conditions before any ancillary checks.

Repeat with 10% occupancy. Then stress the primary 30% case with independent Gaussian arrival jitter of 0.12 and 0.40 cadences on each sweep before assigning the nearest usable exposure. Record missing exposures, empty intersections, full transfers, timing aliases and the sign of the recovered drift. Include all clocks in denominators. These are new draws on shared backgrounds, not independent samples of stars or evidence for a cosmic clock.
