# How long should the receiver pool phases?

**Pooling helped at short times. At long times it could erase most of the advantage.** In a new 512-second portion of a Cassini X-band observation, two stations read 67.23% of inserted signs correctly together at 10 ms with a passive oscillator and one phase slope per 64 packets. The local negative doubler gave 67.32%. The forecast of at least a tie failed by 0.09 percentage points.

![Joint performance versus packets used for a shared slope at three slot durations](blocks.png)

## Test on a real link

The [earlier measurements](../spacecraft_gap/data.md) used different portions of these two [NASA PDS files](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=CO-S-RSS-1-SAGR1-V1.0). On 2 May 2005, 23:49:00 UTC, the two frequency pilots selected 9 Hz after station tracking. Their peak-to-median ratios were 14,174 and 2,918. The next 512 seconds supplied the tests. The 10 ms power relative to a +100 Hz control was 99.5 and 21.4. The [range ledger](train_ranges.json) covers all 1,026 verified one-second headers and 1,026,000 complex samples. DSS-14 reported two-way tracking. DSS-25 reported three-way tracking with DSS-14 as uplink. The [uplink identifier](https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/document/dsn_0159-science.2001-02-28.pdf#page=35) is meaningful for three-way tracking.

Both models spend one ±5.625° input per four readings and hide slot 2. A passive step after slot 0 persists. The [pooled receiver](../plateau_link/proof.md) estimates a common phase slope from within-level measurements on successive packets. The negative doubler uses a kick before update two and a local three-phase statistic. We rotate the whole measured phasor, including its noise. All commands are simulated. The recordings contain no observed instance of the proposed oscillator.

| Slot width | Packets | Passive, one packet | 4 packets | 16 packets | 64 packets | 128 packets | Local doubler |
|---|---:|---:|---:|---:|---:|---:|---:|
| 10 ms | 12,800 | 47.73% | 56.42% | 64.10% | 67.23% | 67.83% | 67.32% |
| 25 ms | 5,120 | 57.60% | 67.68% | 77.16% | 80.79% | 81.53% | 80.25% |
| 50 ms | 2,560 | 66.02% | 78.24% | 87.42% | 90.98% | 91.54% | 89.45% |
| 125 ms | 1,024 | 80.42% | 91.41% | 97.27% | 94.34% | 81.01% | 97.85% |
| 250 ms | 512 | 91.70% | 97.07% | 96.58% | 66.60% | 59.18% | 99.71% |

On the primary 10 ms schedule the gain over packet-by-packet passive readout was 19.30 and 19.69 percentage points in the two halves, exceeding the [ten-point forecast](protocol.md). All three primary methods were near 25% on the off-carrier control. At 250 ms, increasing the fit from four to 128 packets extended its duration from 4 to 128 seconds. Accuracy fell by 37.89 points. A longer fit trades measurement noise against departure from constant phase rate. This comparison alone does not isolate a cause for the drift.

The [complete scores](scores.json) include both stations separately, angular residuals, four-packet slope changes, half-interval comparisons and rates charging the pilot second. Each width uses 16 binary streams plus their complements on the same recorded disturbances. These repeats do not multiply the number of independent observations. The ideal Gaussian bound need not hold on this path. The observation tests a receiver on measured backgrounds and provides no evidence about the spacecraft's message.

Run `python -B verify.py` with NumPy to replay the results and check the contrasts and direct least-squares calculations. To repeat the acquisition, run `python -B capture.py --fetch` with Requests, then `python -B verify.py --raw`. `python -B figure.py` redraws the plot with Matplotlib.
