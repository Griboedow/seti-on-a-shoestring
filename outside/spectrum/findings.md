# SPHEREx cannot choose between the two weak WISE predictions

**Neither 0.62% waveform improved the 2025–26 measurements of LHS 1817 near 4.6 µm.** Compared with constant flux within each season and channel, squared error rose 15.1% for the orbit and 5.8% for its seasonal alternative. This test recovered fewer than half of injected weak signals. A persistent 5.7% wave like the one in 2010 also failed, despite full recovery in simulations.

![Differences between 14 repeated SPHEREx measurements, the two predicted differences and recovery at both amplitudes](forecasts.png)

## What the archive can distinguish

We used [archived SPHEREx exposures](../../binary/phase_inputs.csv) from [DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://doi.org/10.26131/IRSA662). The [earlier study](../../binary/findings.md) used the published orbit. This [planned comparison](plan.md) fixed each clock to its own peak from the first 27 WISE scans in 2010. The orbit has period 7.43827 h. The seasonal alternative takes 45.5 seconds longer. We converted both fractional waves to log flux and removed separate means for every season and nominal wavelength channel from observations and predictions.

Of 64 D6 exposures, **28 formed 14 pairs across 17 visits**. Removing means preserved 62.5% and 46.3% of the respective [template powers](coverage.csv) on those exposures. At 0.62%, the predictions differed by 0.292% RMS after subtraction. The middle season supplied 11 pairs and 99.6% of the squared separation. The [D6 pair differences](d6.csv) use later minus earlier log flux times 100. Vertical lines separate seasons and the recovery threshold is 80%.

| D6 forecast | Seasons improving | Wins after omitting one visit | Recovered | Selected with no addition | Selected with rival added |
|---|---:|---:|---:|---:|---:|
| Orbit, 0.62% | 1/3 | 0/17 | 902/2,048 | 5/2,048 | 43/2,048 |
| Seasonal, 0.62% | 0/3 | 0/17 | 759/2,048 | 63/2,048 | 35/2,048 |
| Orbit, 5.7% | 1/3 | 0/17 | 2,048/2,048 | 0/2,048 | 0/2,048 |
| Seasonal, 5.7% | 0/3 | 0/17 | 2,048/2,048 | 0/2,048 | 0/2,048 |

A win requires beating both zero modulation and the other clock. The [observed scores](scores.csv) used fixed amplitudes. The fitted scales in [results](results.csv) are descriptive only. For sensitivity we reversed centered residuals at random by visit, removed cell means again and added a prescribed wave. In a pair, reversing just one visit erases the measured contrast after centering. This can make recovery optimistic. The simulations assume sign symmetry and cannot capture all wavelength or calibration errors.

## Controls and limits

* The largest difference, between obs036 and obs050, accounts for 58% of the D6 squared error without modulation. It is +7.43 in log flux times 100, versus +1.23 for the western star. The wavelengths differ by 0.018 µm. This limits a variability interpretation. Neither clock wins on [removing either visit](deletions.csv).
* Dividing by the western star leaves both weak D6 predictions worse than constant. In the shorter wavelength D5 data, 33 of 67 exposures supply 19 degrees of freedom. The orbital wave lowers error by 4.2% in the binary and 5.9% in the western star, then raises it by 7.6% in their ratio. The binary improved in only one season.
* Requiring wavelength differences ≤0.005 µm leaves one pair in D6 and nine in D5. Both are below the ten degrees of freedom required for fitting and decisions. Their fixed scores are listed as `tight`. The two instruments sample different passbands and years. These results cannot explain the 2010 variation.

## Reproduce

Run `python score.py`, `python plot.py` and `python verify.py` here. [Templates](templates.csv) give unit cosines at the exposure times, referenced to the first barycentric [WISE scan](../../floor/target.csv). [Verification](verify.py) reconstructs the peaks from 2010 alone and checks the seasonal scores, visit deletions and injection counts using within-cell pair differences. The [image reduction and archive credits](../../binary/findings.md) apply.

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
