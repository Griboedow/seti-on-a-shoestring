# Do paired polarization triples keep the same handedness?

**No pulsar passed the test.** On the later half of each recording, the mean agreement across 191 pulsars was 50.046% near the pulse and 50.021% in quiet windows. Twelve sources gave unadjusted p < 0.05 near the pulse and fourteen did so in the control. The combined on-pulse result was p = 0.7323 against a threshold of 0.00625. The control gave p = 0.1717.

## What the receiver can see

An ordered triple of polarization vectors (Q, U, V) has a handedness given by the sign of its determinant. A sender can choose that sign afresh and constrain just the next triple to agree. Each sign can look random. If both triples undergo the same change of polarization coordinates, their agreement survives even a reversal of handedness. A rotation that varies from slot to slot can erase it.

The [protocol](protocol.md) fixes the choices, controls and thresholds. The [MeerKAT sample](../data/README.md) contains frequency-averaged measurements. This test assumes a packet grid that starts at a fixed longitude on every rotation. The [Green Bank test](../voltages/README.md) instead uses a fixed slot duration in recorded voltages.

* For each pulsar use two 96-bin windows, one around the main pulse and one in the archive's quiet region. J1112−6103 had no disjoint quiet window of this size within a single rotation. The remaining 191 recordings contributed 198,144 rotations in complete groups of 128.
* Choose a slot width of one, two or four bins and a packet offset on the first half. Freeze that choice from 42 possible grids. Apply it to both windows in the second half. Each window contributed 587,264 six-slot frames across sources.
* Compare agreement to a control that exchanges the second triples between adjacent rotations at the same longitude. Subtract the average advantage at the other five packet phases. This tests whether agreement follows the chosen alignment beyond a stable polarization profile.
* Use 32 time blocks per validation half and 65,535 random sign reversals of block scores plus the observation. The reference assumes approximately symmetric and independent block contrasts. Pulse modes, gain changes and correlated interference can violate those assumptions.

[J1910+0728](results.csv) had the smallest on-pulse p. Its 1.271 ms slots gave 52.018% agreement in 1,536 validation frames against 50.130% in the quiet window. The contrast rank of 0.00102 rose to **0.195** after correcting for 191 pulsars. The population statistic stayed negative on dropping any single source. See the [complete summary](summary.json) and [window positions and exclusions](exposure.json).

## Sensitivity on recorded backgrounds

We added synthetic isotropic Stokes vectors in one-bin slots to the first twelve eligible pulsars by name. Four paired trials per pulsar reused up to 1,024 measured rotations each. We repeated grid selection and the individual screen for every trial. The amplitude unit is the median off-pulse vector length in the training data.

| Added vector length | Linked triples passing | Independent triples passing |
|---:|---:|---:|
| 1 unit | 38/48 | 0/48 |
| 2 units | 48/48 | 0/48 |
| 4 units | 48/48 | 0/48 |

These [paired trials](injected.json) test geometry on a small set of backgrounds. The [recovery fractions](sensitivity.json) cannot be converted to transmitter power. Adding Q, U and V after detection omits propagation, the intensity constraint and the instrument response.

## Replay

Run `python verify.py` here to check direct determinants, grid alignment, the per-source scores and the sensitivity summaries offline. [Reduced measurements](measurements.npz) hold integer sums of sign products and paired differences indexed by source, window, time block, grid and statistic. The [injection measurements](sensitivity.npz) permit rescoring without fetching the profiles.

To repeat the reduction, follow the [acquisition steps](../data/README.md), then run these commands from this directory with the same cache path.

```text
python measure.py D:/data/tpa
python evaluate.py
python inject.py --cache D:/data/tpa
python verify.py
```
