# A fixed-open shutter on MV Lyrae's ultraviolet light

**Longer integrations helped. A stable optimum did not emerge.** We simulated a shutter on 5,604 ten-second [XMM-Newton measurements](protocol.md) of MV Lyrae. Each frame passes either its first or second half. Six frames encode one bit as 010101 or 101010. A clocked receiver reads the bit by comparing the sizes of successive changes in light. No shutter or message was observed.

Five exposures selected an 80 s tick, or **16 minutes per bit**. The next two groups each contained four exposures from the same observation. We had required the selected tick to beat both endpoints by five percentage points in each group.

| Tick | Group B | Group C |
|---|---:|---:|
| 10 s | 64.8% | 61.9% |
| 60 s | 81.8% | 76.9% |
| **80 s selected** | **79.0%** | **75.4%** |
| 120 s | 71.3% | 83.0% |

![Accuracy by tick duration and the 80 s versus 120 s comparison within each exposure](duration.png)

At 80 s, a Gaussian receiver reached 79.6% and 75.9%. Randomizing Fourier phases while preserving the log spectrum gave 79.6% and 77.1%. Shuffling the samples gave 48.9% and 50.3%. **Ordinary time correlations can explain the performance.** The 60 s results bracket [Kepler's roughly 80%](../sample_gate/repeat.csv) at a similar cadence. The instruments, passbands, dates and alignment averages differ.

The primary scores average over overlapping word starts and both possible messages. Only 16 disjoint starts fit in each test group at 80 s. An [instrument audit](checks.md) also found detector warnings in all calibration and three of the first four test exposures. All five exposures without that warning favored 120 s over 80 s.

Run `python verify.py` for offline replay. See the [frozen protocol](protocol.md), [results by duration](curve.csv), [controls and raw replay](checks.md) and [decision](decision.json). XMM-Newton is an ESA science mission with contributions from ESA Member States and NASA. The observation-derived arrays are for [noncommercial use with acknowledgment](https://heasarc.gsfc.nasa.gov/docs/heasarc/data_policy.html).
