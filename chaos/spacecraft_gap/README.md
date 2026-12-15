# Can two receivers recover a weak phase change with one reading missing?

**The 90% forecast failed at 10 ms.** Two Goldstone stations recorded the same Cassini X-band carrier on 2 May 2005. We replayed hypothetical ±5.625° field-phase inputs against those measured disturbances. Both receivers recovered the sign on 67.88% of early trials and 68.20% about an hour after calibration. No sign was inferred from the original transmission.

The [protocol](protocol.md) fixes four slots per packet. An ideal oscillator multiplies its phase by −2 per step. A kick just before the second update gives a fourfold response in `2q₀ − 3q₁ + q₃`. This cancels a constant phase and linear slope without reading q₂. We tried both input signs on each of 3,200 packets per interval. Thus each column below counts successes out of 6,400 paired trials.

| Interval start UTC | DSS-14 | DSS-25 | Agree | Both correct | Passive, both correct | Four reads, both correct |
|---|---:|---:|---:|---:|---:|---:|
| [22:31](early_trials.csv) | 5,807 | 4,740 | 4,541 | 4,344 | 3,088 | 4,180 |
| [23:30](late_trials.csv) | 5,835 | 4,752 | 4,543 | 4,365 | 3,077 | 4,201 |

Late [residual RMS](late_precision.csv) was 16.64° and 35.11°. Only 1,292 of the 3,200 packets supported both possible signs at both stations. A +100 Hz reference and independent uniform phases gave 25.08% and 25.39% joint success. The planned 125 ms and 250 ms diagnostics reached 95.51% and 94.53% on fewer packets from the same interval.

At ±π/128 the late 10 ms advantage was 5.45 percentage points over passive input and just 0.06 points over the four-read reversal. Only the first met its five-point forecast. Doubling the passive input matches the missing-read result exactly. The replay rotates the entire measured sample and assumes a noiseless internal oscillator. The stations share a site and propagation path.

![At longer integration times both receivers become more accurate. In a later interval one frequency update improved long slots and cost slightly more than it gained at short slots.](station_gap.png)

## When recalibration pays

A [separate prediction](retune.md) used 256 new seconds from 23:40. Each reserved pilot selected 9 Hz at both stations, down from the original 12 Hz digital reference. At 250 ms, periodic updates restored 5.64× and 5.61× as much power on matching packets. A slope correction between readings cannot recover power lost to phase winding **within** a slot.

[Jointly correct decisions per scheduled second](retune.csv) at ±π/64 include all pilot costs within this interval. Both directions of the forecast held.

| Slot | Original reference | One 1 s update | 1 s every 16 s |
|---|---:|---:|---:|
| 10 ms | 12.045 | 12.006 | 11.268 |
| 250 ms | 0.668 | 0.908 | 0.857 |

The rates include chance successes. They measure a calibration tradeoff on one pass and do not estimate information capacity.

## Reproduce

Run `python -B verify.py` with NumPy for all 490 settings from the included reductions. To repeat the [PDS range acquisition](data.md) with Requests, run `python -B study.py` and `python -B retune.py`, then `python -B verify.py --raw`. The raw audit checks 1,056 record headers, replaces omitted samples with NaNs and repeats the projections. Use `python -B figure.py` with Matplotlib to redraw the figure.
