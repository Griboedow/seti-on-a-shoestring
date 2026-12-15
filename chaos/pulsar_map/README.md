# Does a pulsar's received phase follow an expanding map?

**The frozen map failed both forecasts.** Three fresh blocks of 32 rotations from [Dwingeloo B1642−03](../pulsar_field/protocol.md) show excess pulse power at the [corrected gate](../pulsar_field/second.md). They are separate intervals in one recording. The [protocol](protocol.md) tested whether one narrow frequency bin carried a fixed rule for changes in the complex field phase from spin to spin.

G supplied 758 power-qualified bins out of 207,360, giving 2,968 eligible bin and multiplier pairs after the other cuts. Its strongest map at 445.220383 MHz predicted the next increment as −3 times the previous increment plus 2.333 radians, modulo 2π.

| Block | Pulse excess¹ | Bin power ratio | Projected map score | Off magnitude | Pass |
|---|---:|---:|---:|---:|---|
| G discovery | 0.797% | 2.142 | 0.491 | 0.042 | Yes |
| H | 0.585% | 1.196 | 0.090 | 0.047 | No |
| I | 0.734% | 1.564 | 0.037 | 0.131 | No |

¹ Mean over spins of the channel median of twice the power difference divided by the sum. Pooled excess was 0.839% below 438 MHz and 0.540% above. H and I missed both the 2× power and 0.40 score thresholds.

## What this receiver could recover

[Blind simulated trials](sensitivity.csv) added one component after channelization. Each row used 64 retained bins, all four multipliers and the actual backgrounds. In each trial the best injected-bin map competed with the unchanged discovery winner. Errors count only the 60 validation symbols per successful recovery of the correct bin and multiplier.

| Added amplitude / discovery off RMS | Recovered | Validation bit errors |
|---:|---:|---:|
| 2 | 4/64 | 41/240 |
| 4 | 46/64 | 281/2,760 |
| 8 | 62/64 | 101/3,720 |
| 16 | 62/64 | 1/3,720 |

At 8×, changing the angle in I, a steady carrier, independent phases and a common component in both gates each yielded zero recoveries. **A message-free expanding map with small jitter passed 61/64.** This test measures a phase constraint. Even a repeatable constraint would require independent evidence for a message. We decoded only injected symbols. The test has little reach for weak signals, drift, mismatched clocks or other codes.

## Can smooth fluctuations be separated from two phase choices?

In a [second simulation](shape.md) we tested the fourth harmonic of the phase left over after applying the fitted rule. It has opposite signs near zero and near ±45°. We also required both signs of the phase choice to recur. These are fresh simulations on the same recorded backgrounds, with no change to the original sky verdict.

| At eight times the background RMS | Original map | Also passes the shape check |
|---|---:|---:|
| Random binary choices | 63/64 | 37/64 |
| Small Gaussian fluctuations | 62/64 | 0/64 |
| Gaussian fluctuations with the same RMS displacement as the choices | 54/64 | 0/64 |
| Fixed eight-step repeating pattern | 58/64 | 42/64 |

The [extra check](shape.csv) rejects both smooth controls at a cost in sensitivity. At amplitude four, only 3/64 binary trials remain. A timer with no input can still reproduce this signature. Establishing useful information would require an independent prediction about the sequence of choices.

## Replay

Run `python verify.py` here for an offline check of byte ranges, the forecast, three scores, pulse summaries and seeded injections. The small NumPy files retain matched on/off coefficients for 64 injection bins. `python verify.py --raw` also hashes the 192 shared cached ranges and repeats selection and reduction. With an empty cache, run `python measure.py G H I` to retrieve [the archived data](https://data.camras.nl/pulsars/2023-01-08_1328_B1642-03.sigmf-data) in ranges, then `python symbols.py` and `python verify.py --raw`. Requires NumPy, pandas, SciPy and requests. The [protocol pin](plan.json) preceded G and the [forecast pin](lock.json) preceded H/I. They are local integrity checks.

Run `python shape.py` to rebuild the follow-up simulation table.

Credit to Clubdag, CAMRAS Dwingeloo, 2023-01-08, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived coefficients use dispersion delays, Fourier transforms and corrections for fractional window starts.
