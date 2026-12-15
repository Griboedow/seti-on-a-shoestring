# Could small changes in a star’s pulse times carry bits?

**No timing grid repeated in the three stars.** The experiment does show why a naturally irregular clock could be useful. In simulations, the same bounded shift changed the overall spread of V445 Lyr’s pulse intervals much less than it changed two quieter stars. The price was poorer recovery of small adjustments.

A hypothetical sender estimates the next pulse and moves it to the nearest allowed interval. Even steps represent zero and odd steps represent one. Each pulse needs at most one step of adjustment, regardless of earlier timing drift. These stars would supply roughly two binary symbols per day without gaps or redundancy. This [design](design.md) assumes two-way timing control. No such actuator is known for these stars.

![Measured interval widths and recovery of planted timing adjustments in three Kepler RR Lyrae stars](timing.png)

## Test on Kepler photometry

The [selected sample](selection.csv) contains all three stars with at least nine short-cadence products in the [Konkoly lists](https://kik.konkoly.hu/data_en.html). We fit 2,151 cycles from 1,629,968 usable exposures in 47 monthly files and tested 1,761 uninterrupted intervals. We froze [one grid per star](forecast.csv) before retrieving [both later blocks](visits.csv). Even and odd exposures gave separate timing estimates. Their combination had to score at least 0.28 in every block.

| Star | Intervals A / B / C | Step, s | A score | B | C | [Adjusted p](results.csv) |
|---|---:|---:|---:|---:|---:|---:|
| V445 Lyr | 173 / 207 / 325 | 20.30 | 0.213 | −0.076 | −0.043 | 0.997 |
| V784 Cyg | 199 / 313 / 171 | 12.70 | 0.175 | −0.038 | 0.010 | 0.931 |
| V2470 Cyg | 117 / 153 / 103 | 9.38 | 0.182 | −0.011 | 0.120 | 0.682 |

All three failed already in A. The [999 matched controls](controls.csv) compare the weaker later score against the best of three stars under restricted Fourier phase randomization. They preserve the gaps and each continuous run’s power spectrum. They cannot represent every natural process.

## What the simulations establish

A 192 s grid took [about 111 s RMS displacement](cost.csv), roughly 0.25% of a cycle. The central 90% interval width increased by 11% for V445 Lyr and by factors of 9–10 for the quieter stars. At 48 s both quiet stars passed all 32 injections and V445 Lyr passed none. A separate [flux-level replay](waveform.csv) recovered all 1,272 validation bits at 192 s. Only synthetic signals supplied known bits.

**Two counterexamples passed even the surrogate test on V445 Lyr.** Snapping each pulse to the nearest point without a message produced a convincing grid. Rounding measured times to Kepler exposures produced a false 9.79 s grid near one sixth of the instrument cadence. A [direct clock check](readout.csv) exposed that alias. A regular spacing alone cannot establish communication or deterministic chaos.

See the [frozen protocol](protocol.md) and [checks and reproduction](checks.md). Run `python verify.py` here for offline replay.
