# Can a pump make the direction of a gate sweep easier to read?

**Yes, in the published phase plots. The predicted loss of that advantage at high speed failed.** At the same instantaneous gate voltage, the two sweep directions could be more than 90° apart in phase. Switching on the pump expanded the gate range meeting that criterion by **0.30 V** at the slowest rate and **0.31 V** at the fastest. The fast result pools several sweeps. Individual sweeps have gaps.

[Nosan et al.](https://doi.org/10.1103/PhysRevE.99.062205) measured a varactor resonator driven at a fixed frequency, with or without a 5 V pump at twice that frequency. Both runs used the same 50 mV bias drive and a sinusoidal ±0.45 V tuning command. The authors found that ordinary lag produces hysteresis at fast rates even with the pump off. We asked how much of each loop gives a large phase separation.

## Width of the gate range with at least 90° separation

| Gate period | Pump on | Pump off | Added width | Continuous through zero, on / off |
|---|---:|---:|---:|---:|
| 67 ms | 0.30 V | 0.00 V | 0.30 V | 0.30 / 0.00 V |
| 12.5 ms | 0.09 V | 0.00 V | 0.09 V | 0.09 / 0.00 V |
| 6.7 ms | 0.13 V | 0.00 V | 0.13 V | 0.13 / 0.00 V |
| 2 ms | 0.15 V | 0.00 V | 0.15 V | 0.15 / 0.00 V |
| 0.33 ms | 0.34 V | 0.03 V | 0.31 V | 0.21 / 0.00 V |

We used 56,459 complete **measurement markers** from [Fig. 4](https://arxiv.org/pdf/1901.07764#page=3), excluding clipped markers and simulation lines. Their drawing order follows alternating voltage sweeps. We matched the nearest marker on each leg to 80 gate values between −0.40 and +0.40 V. Circular differences cancel the vertical display offsets. All 800 comparisons had support within 14 mV on both legs.

The [forecast](protocol.md) required at least 0.10 V of added width at 67 ms and less than 0.10 V at 0.33 ms. The latter failed across all [checks](scores.json). At the fastest rate the added width was 0.265 V on a finer grid, 0.27–0.31 V with interpolation and 0.25–0.36 V when the criterion varied from 99° to 81°. Some of the fast separation comes from isolated intervals.

## Did the fast result recur?

A [follow-up](repeat_plan.md) split each 0.33 ms plot into five pairs of consecutive opposite legs. Within the central ±0.05 V, all 34 covered comparisons out of 50 met the threshold with pumping. **Sixteen lacked a nearby observation on at least one leg.** Without pumping all 50 were covered and none met the threshold. Only five of ten gate bins passed in at least four pairs with pumping, missing the predicted six. The pooled width cannot establish dependable readout on every sweep.

These are geometric measurements from a figure. The two legs sample a periodic command. There are no independent random bits, calibrated phase errors during amplitude dips or verified hardware timestamps. The drive amplitudes do not give port currents or energy. Unlike the [simulated work calculation](../pump_budget/README.md), this experiment cannot price the extra pump or the command. Ordinary driven dynamics suffice to produce a history-dependent phase response.

## Reproduce

Run `python -B verify.py` with NumPy to check [margins](margins.json), [recurrence](repeated.json), synthetic controls and file hashes offline. Add `--fetch` with requests and pypdf to retrieve the pinned 8.97 MB PDF and reproduce both measurements. Use `--raw` for a cached copy. The raw check independently recomputes all 800 primary distances. [Calibration details](calibration.md) distinguish measurement fills from simulated strokes. The source and individual coordinates are not redistributed.
