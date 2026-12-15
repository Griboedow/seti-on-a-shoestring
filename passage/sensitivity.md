# A pair score can come from one end alone

**The original test would pass 23 of 128 departure-only signals and 15 of 128 arrival-only signals.** Even if only the departure brightens on every trip, the arrival window sometimes lands on a positive noise fluctuation. Repetition can then increase the pair score. A positive aggregate arrival score alone provides weak protection. We found this in the [early-data trials](injections.csv) before retrieving Q9–17.

We keep the [primary rule](protocol.md) unchanged. For interpretation we add one [diagnostic](endpoints.py) before viewing the later light curves. Both endpoint sums must **separately** rank in the top 0.625% of comparable orbital phases, in addition to passing the primary rule. Report any overlap of the two sets of three-cadence windows in actual data. A departure near an arrival from a different trip can reuse the same samples. This diagnostic can question a positive result. It cannot promote a failed one.

## Artificial signals on actual early light curves

The [simulation](recovery.py) selected one direction per star by a deterministic hash, taking the first 128 distinct hosts. Only 102 passed the exposure and phase coverage criteria. We added a positive pulse to the cadence nearest each predicted time before detrending. An amplitude of one means one robust standard deviation of a single cadence about the rolling median in its quarter. Across the 128 stars the median scale was 276 parts per million, with a 10th to 90th percentile range of 94–569. This experiment evaluates a **specified schedule** using the later thresholds. Discovery among 1,578 directions could lose more signals.

| Pulses | Amplitude | Fraction of trips | Timing scatter | Primary passes | Also pass both ranks |
|---|---:|---:|---:|---:|---:|
| None | 0 | – | – | 1 | 0 |
| Both | 1 | 100% | 0 | 21 | 4 |
| Both | 2 | 100% | 0 | 62 | 17 |
| Both | 4 | 100% | 0 | 79 | 32 |
| Both | 8 | 100% | 0 | 78 | 33 |
| Both | 4 | 50% | 0 | 68 | 23 |
| Both | 4 | 20% | 0 | 46 | 10 |
| Both | 4 | 100% | 30 min | 95 | 45 |
| Both | 4 | 100% | 120 min | 19 | 1 |
| Departure only | 4 | 100% | 0 | 23 | 0 |
| Arrival only | 4 | 100% | 0 | 15 | 0 |

Counts use all 128 scheduled systems per row. The [summary](endpoint_tests.csv) shows the eligible counts. Each duty fraction was implemented as a shared random draw per trip. Timing errors were independent Gaussian draws for the two endpoints. The same noise, missing data and random draws recur across rows.

The three-sample window admits a pulse over a range of offsets. Neighbouring trial phases can therefore tie or beat a centered prediction even for a bright signal. The experiment with 30 minutes of scatter sometimes did better than the one with perfect timing. This is a warning about how the phase comparison works. It gives no reason to infer that real sources have a preferred timing jitter.

The two endpoint ranks eliminated the one-sided passes in this small exercise and also discarded 47 of the 79 nominal four-scale recoveries. Even a repeat at both ends would need separate tests for stellar variability, neighbouring sources, detector artifacts and orbital uncertainties. See the [independent timing calculations](../passage_orbits/README.md).
