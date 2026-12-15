# Can two radio telescopes read a small phase change on a continuum source?

**No native detection on 3C286 or OQ208.** On the measured 3C286 background the [three-read receiver](../gap_bridge/README.md) accepted 62/64 known shared insertions. On the weakly polarized comparison it accepted 0/64. This is a useful instrumental sensitivity check. We could not establish the required relation between receiver phase and sky polarization.

These are separate pointings in the [same EVN experiment](data.md) as [W75N](../maser_bridge/README.md). A 3C286 pilot set the reference phase at Jodrell Bank (JB) and Westerbork (WB). An OQ208 pilot estimated the stationary complex offset. We then used two later 512 s scans per direction without adjusting either setting.

## Which measurements qualified?

Without subtracting the offset, **zero** complete target packets met the two-station amplitude cut. After subtraction, all 32 per scan did. The [predeclared checks](protocol.md) also required the mean target magnitude to reach five times the comparison RMS and the relative phase to track the predicted feed rotation within 20°.

| [Held-out scan](phase.csv) | Target / OQ208 RMS, JB and WB | Measured / expected phase at JB | Measured / expected phase at WB |
|---|---:|---:|---:|
| A | 32.77, 5.69 | +38.28° / −55.79° | −1.13° / 0° |
| B | 5.19, 5.68 | +46.74° / −60.25° | +3.90° / 0° |

**JB failed both rotation checks.** Reversing the predicted sign would leave errors of −17.51° and −13.50°. We kept the original decision and [locked a separate test](orientation.md) of that reversal before opening two earlier scans. On those [unused times](orientation.csv), JB measured −56.99° against −77.64° predicted, missing by **20.65°**. WB missed by 2.16°. Both passed the amplitude requirement. The opposite sign is closer at all three times, but the frozen calibration cannot establish absolute handedness at the requested precision.

## What the instrument could distinguish

The receiver reads positions 0, 1 and 3 of a four-tick packet. A shared kick of ±π/32 on a negative doubling trajectory predicts ±22.5° in the wrapped residual 2q₀ − 3q₁ + q₃. On 3C286 its measured [RMS](coverage.csv) was 4.04° and 5.90° at JB, 10.14° and 16.25° at WB. The stations agreed on the residual sign in only 21/32 and 15/32 packets. Smooth phases passed both local continuity checks, but the first increment concentration exceeded 0.999 against a maximum of 0.45.

| [Added trajectory](trials.csv) on 3C286 | Basic | Primary |
|---|---:|---:|
| Shared random commands | 62/64 | 62/64 |
| Programmed rotation | 62/64 | 0/64 |
| Passive double input or independent packet starts, each | 0/64 | 0/64 |
| Unrelated commands, 95% positive commands or free evolution, each | 0/64 | 0/64 |
| Alternating commands | 63/64 | 63/64 |
| Two-packet carrier with new commands | 2/64 | 0/64 |
| 31-packet carrier with new commands | 62/64 | 62/64 |
| Single simulated pump path | 1/1 | 1/1 |

The programmed rotation's [late median projections](scores.csv) were 0.941 and 0.146. The primary rule requires both to reach 0.70. Each scan supports just one lag-31 pair, far short of the required 24. A genuine periodic carrier can therefore pass. The optional fourth read alone also accepted independent commands in 64/64 replays.

All insertions rotate the **entire measured complex product**, including noise and residual leakage, on a supplied clock. The same background is reused. This does not measure the detectability of a small separately rotating sky component or prove chaos, communication or continuity across the unrecorded gap. See [data, checks and reproduction](data.md) for the exact limits. Run `python -B verify.py` with NumPy for offline replay.
