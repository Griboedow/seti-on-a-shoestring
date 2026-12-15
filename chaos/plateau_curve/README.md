# A changing frequency rescues the long phase fit

**A receiver estimating one additional frequency derivative recovered 1,023 of 1,024 possible sign placements at both stations on each fresh interval.** With a constant phase rate the same two counts were 765 and 635. A long observation can help a conventional weak phase step if the receiver follows smooth frequency drift. All input steps were artificial.

![Apparent phase steps on unmodified Cassini observations. Allowing a frequency derivative removes the ramp left by a constant rate.](curvature.png)

The [previous comparison](../plateau_radio/README.md) lost accuracy on 128-second fits. We checked two other sections of the same [NASA PDS pass](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=CO-S-RSS-1-SAGR1-V1.0) with a [new prediction](protocol.md). Each used a one-second frequency pilot and 512 subsequent seconds. The [first](t2245_ranges.json) and [second](t2315_ranges.json) acquisitions covered 2,052 verified one-second headers in all. At DSS-14 and DSS-25 the pilots agreed on residual digital frequencies of 12 and 11 Hz respectively by epoch. The lowest on-frequency power contrast against the guard was 20.75.

## Measured disturbances and imposed steps

The passive input persists until the next command. Each packet has four slots of 250 ms and omits the third read. An unknown step could bias a direct fit to phase. Within each group sharing a phase level, we subtract the corresponding group mean from the observed phase and each polynomial column. Only within-group variation determines the fitted clock. Then we measure group-to-group steps after removing the fitted drift. Each arm works separately.

| Both stations right, by start of scored interval | 22:45:01 UTC | 23:15:01 UTC |
|---|---:|---:|
| Passive, 4 s constant rate | 98.14% | 98.34% |
| Passive, 128 s constant rate | 74.71% | 62.01% |
| Passive, 128 s with one derivative | **99.90%** | **99.90%** |
| Passive, 128 s with two derivatives | 99.80% | 99.80% |
| Negative doubler, one packet | 99.71% | 99.51% |
| Earlier half predicts later half, constant rate | 52.38% | 50.00% |
| Earlier half predicts later half, one derivative | 98.41% | 95.63% |

The estimated frequency derivatives ranged from −0.000450 to −0.000390 Hz/s and from −0.000934 to −0.000761 Hz/s over both sites and four blocks per interval. They summarize the residual clock and propagation together. For prediction, we fit only the first 64 seconds. We scored the 63 differences between complete later-side phase levels without updating the clock. The 496/504 and 482/504 correct placements support a smooth short-term correction. We cannot assign its physical origin from these data.

At 10 ms a 128-packet fit spans only 5.12 seconds. Adding the derivative reduced joint passive performance from 67.32% to 66.98% and from 67.95% to 67.49%. For a strictly linear clock, the step estimator's RMS noise factor under independent equal-variance errors increases from 0.837 to 0.852. All guard comparisons stayed near 25%. The [complete results](scores.json) include 125 ms reads, residual variances per degree of freedom, block derivatives and both stations.

Each row uses 16 streams and their complements on the same recorded phasors. With the primary settings a separate calculation on each original disturbance and both input signs reproduced the counts exactly after removing the 16-fold repetition. These placements include both signs on one noise realization and share observations between decisions. The two sites share the spacecraft and much of the signal path. Neither tiny differences near saturation nor a nominal number of synthetic trials establishes a general performance advantage. The study decodes no spacecraft telemetry.

Run `python -B verify.py` with NumPy to replay the results and compare the fit to independent least squares with one level per group. To refetch, run `python -B ranges.py --fetch` with Requests and `python -B verify.py --raw`. `python -B figure.py` redraws the plot with Matplotlib.
