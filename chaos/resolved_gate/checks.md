# Resolved attenuation checks

Each of the 36 possible positions represents the first native sample of a 720 s word on the TESS cadence grid. At the sector 53 choice, the three sectors supplied 1,002, 1,390 and 1,309 complete words in 42, 50 and 53 accepted chunks. Depending on the starting position the word counts ranged from 996 to 1,047, 1,363 to 1,397 and 1,278 to 1,321. The clock test rotates each chunk by whole frames to preserve the native half-frame alignment. It cannot remove a detector effect synchronized to the word. The 20 s timestamps departed from a strict spacecraft count grid by spans of 37.3, 5.1 and 42.4 s in barycentric time.

In the earlier diagnostic sectors, 40 and 41, SAP peaks were 30 and 19 with maximum-adjusted ranks 0.977 and 0.304. The latter coincides with sector 53. Neither sector qualified. In the actual validation the uncertainty channel in 53 and row centroid in 55 had isolated peaks at the acquired position. No single control repeated that result twice. The simultaneous aperture sky, row and column centroids, uncertainty and availability checks are in [measured.csv](measured.csv). These are not independent reference stars.

## Conditional simulations

* In [744 replays](injections.csv), bit accuracy uses only complete words at the injected origin. First take the minimum over both reductions and all three later sectors per trial, then the median over trial messages. The unknown-origin test requires an exact peak and the prescribed ranks in all six evaluations. Two reductions share photons and all trials recycle the same underlying visits.
* A flat source with white noise at the reported error level and the actual masks yielded 36/36 exact passes at 1% and 79.6% median worst bit accuracy. It reached 95.2% at 2%. Directly seeing the time of attenuation removes the need to exploit source fluctuations.
* None of 36 trials per family passed for independent frame choices, repeated identical half choices, phase resets, a 240 s sinusoid or white noise with no attenuation. Deterministic alternation of the two words passed 36/36 at 8% depth. This ambiguity is an expected feature of the template.
* The 24 original simulated schedules use the same complete 12-hour chunks and masks as the summed study. The new reader also changes the score, phase grid and coverage criterion. The separate [continuous timing simulations](timing.csv) change the injected time alone and never rescan the sky.

## Audit

Run from this directory with NumPy and pandas. The [design](plan.json) precedes calibration, which was [sealed](calibration_lock.json) before the [observed scan](results_lock.json). The additional stress has [its own plan](timing_lock.json) and [receipt](timing_receipt.json). These local digests document the sequence without an external timestamp.

- `python verify.py` replays the observed search, checks each injection family, independently sums the fifteen cross products in selected chunks, checks all 999 rotations and reproduces all 24 paired schedules. It also recomputes all 72 timing stresses.
- `python verify.py --all` adds every primary injection. Add `--raw` to recheck original FITS data with Astropy, or `--fetch` with requests to cache any missing products in the local ignored directory.
- `python plot.py` with Matplotlib renders the figure. The science arrays and source digests remain in [word_clock](../word_clock/README.md). Local controls.npz holds per-chunk agreement and count profiles. offsets.npz stores elapsed-time differences relative to sector 53 in 0.01 s units, with unused placeholders at gaps.
