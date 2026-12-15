# Which light changed in the three stars?

Before reading the later photometry, we can ask which of the [three predictions](predictions.csv) matches a simple physical picture. If the area emitting at one fixed temperature changes, the ratio of the two flux changes is fixed. Constant starlight cancels in the subtraction.

We used the temperatures from [Contardo & Hogg, Table 2](https://arxiv.org/pdf/2403.18941#page=23) for the time-averaged excess, integrated a blackbody through the [WISE photon response curves](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html) and normalized to the [CALSPEC Vega spectrum](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). [Calculation](thermal.py) and [full table](thermal.csv).

| Field | Temperature | Predicted W1/W2 step | Measured early step | W1 change predicted from W2 | Measured early W1 change |
|---|---:|---:|---:|---:|---:|
| C41 | 450 K | 0.21 | 0.95 | 0.016 mJy | 0.071 mJy |
| C05 | 895 K | 0.69 | 0.53 | 0.113 mJy | 0.087 mJy |
| C37 | 940 K | 0.73 | 0.98 | 0.119 mJy | 0.160 mJy |

The early change at C41 looks too blue for the fitted temperature. The discrepancy is 3.5 times the noise scale **conditional on the early split**, which was itself chosen using both bands. The temperature fit has uncertainty too. Selection, stellar variability, correlated calibration errors, changing temperature or multiple components can all affect this comparison.

## Later check

Keep the original [joint test](protocol.md) unchanged. As a secondary diagnostic, divide the later visits by **W2 alone** at the midpoint of the two frozen W2 levels. Use inverse-variance weighted means in each group to estimate the W1 change without using W1 to assign a state. Compare the observed W1 difference to the prediction from each of the two columns above, using the frozen early W2 step. Also report the measured W2 difference and the mean centroid displacement. Require at least three visits in each group before interpreting a difference.

The two bands share a pointing and can share systematics. For each comparison star use the actual target's W2 state labels by visit number to compute the fractional W1 change. Omit comparisons with fewer than three visits per state. This is a local check for common changes, with limited precision. Interpret all estimates as diagnostics of the three preselected candidates. No additional candidate can qualify through this check.
