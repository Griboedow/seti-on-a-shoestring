# Can an existing chaotic oscillator make a small input easier to read?

**Waiting helped at the output. The periodic circuit did about as well.** In [Fu et al.'s physical experiment](sources.md), a narrowband waveform drove a single-transistor oscillator. We paired the periodic and chaotic operating settings by matching the recorded input. The six records supplied 6,953 aligned test times across three frequency settings. Consecutive samples are strongly dependent.

We predicted the drive from its recent history. The unexpected part, measured in volts, was the signal to recover. Could one output reading reveal its sign? The receiver also knew the earlier output history. All lags and prediction rules were [frozen](protocol.md) on the first 20 s before scoring two unused sections of each waveform.

| Circuit | Chosen delay | Immediate output | Delayed output | Periodic setting at its own best pilot delay |
|---|---:|---:|---:|---:|
| 5 Hz | 150 ms | 55.4 / 57.8% | 63.3 / 63.9% | 62.9 / 63.0% |
| 10 Hz | 380 ms | 49.2 / 48.6% | 55.9 / 54.7% | 56.0 / 54.6% |
| 15 Hz | 130 ms | 46.5 / 47.3% | 65.8 / 66.6% | 67.0 / 66.9% |

Each pair shows balanced accuracy in sections B and C. Two frequencies passed the [delay test](decisions.csv). None passed the comparison against ordinary alternatives.

![Measured 15 Hz delay benefit and modeled loss of accuracy when disturbances enter with the input](response.png)

**Why this matters.** A device with access only to a noisy downstream measurement could benefit from waiting. At 15 Hz, with 100 mV of modeled readout noise and 10 mV of input noise, the delayed output reached 63–64% versus 55–56% for an immediate reading of the drive. The periodic circuit reached 63–64% too. Waiting 70 ms and reading the continuing drive itself gave 70–73%.

This experiment used continuous forcing. No isolated bit was injected. Future drive samples explained over 99% of the 15 Hz input surprise. Ordinary filtering and continued forcing can account for a large apparent response. The test establishes neither amplification of a single kick by chaos nor reduced energy per bit.

[Noise comparison and replay](checks.md) · [Measured results](scores.csv) · [Source attribution](sources.md). Run `python verify.py` offline.

