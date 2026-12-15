# Can an unknown phase rate reveal a moving grid in B0329+54?

**The pulse was clear. No phase grid qualified on the first 192 test rotations.** Allowing the boundary to move did recover many simulated signals that a stationary receiver missed. A deterministic table carrying no message passed the same test.

![Pulse acquired in the first sixteen rotations and sensitivity of the moving-grid search to injected signals](pulse_grid.png)

## One pulse clock, two comparison gates

We used [Green Bank scan 9 of B0329+54](acquisition.md) on 26 August 2017, a different observation from the [Dwingeloo power study](../pulsar_order/README.md). The first 16 rotations in 187.5 MHz of detected power fixed the sampling longitude. The two half-band profiles reached 4.65% and 4.17% above their medians at that longitude. We then read one 2.93 MHz channel of complex X and Y voltages in three 5.59 ms gates per spin. All 384 rotations passed the data checks, totaling 2.147 s per gate. The [pulse contrast](pulse.csv), mean difference divided by sum per spin, was 2.42% against the half-turn gate and 2.41% against the quarter-turn gate. Both comparisons stayed positive in all three groups.

The [receiver](protocol.md) takes one field angle θ per spin per bin and feed. With z = exp(imθ), a doubling fractional phase predicts a rotating axis for zₙ² conj(zₙ₊₁). Fitting that rate and angle also fixes the expected phase of zₙ⁴ conj(zₙ₊₂). We searched 8,192 rates at each order 2–16. The [training fit](forecast.json) stayed fixed over two later groups of 96 rotations.

Of 28,836 feed and frequency positions, 227 met the 1.30 on/control power ratio on A, 12 through B and none through C. Across the 3,405 admitted position/order pairs, even the strongest training projection was below 0.35. The maximum was 0.216 at zero rate and 0.269 with reversed spin order. The following [moving-grid maximum](sky.csv) is a diagnostic only, at −240.862 kHz in digital channel coordinates, feed Y, order 16.

| Group | On/control power | One step ≥0.35 | Two steps ≥0.18 |
|---|---:|---:|---:|
| A | 1.338 | 0.275 | 0.009 |
| B | 1.199 | 0.107 | 0.117 |
| C | 1.341 | 0.174 | −0.069 |

## What survives on these backgrounds?

[Additive replays](sensitivity.csv) used 64 measured positions per setting. Counts require the correct bin and order to win and transfer in both later groups. Amplitude is relative to that feed's off/blank RMS. The stationary comparison recovered zero moving signals at every listed setting.

| Injected moving grid | 2× | 4× | 8× | 16× |
|---|---:|---:|---:|---:|
| 2 sectors | 0 | 28 | 63 | 63 |
| 4 sectors | 0 | 0 | 28 | 62 |
| 8 sectors | 0 | 0 | 0 | 27 |

At 8× a truly stationary four-sector grid transferred 32/64 times with the rate fixed to zero and 25/64 with the rate fitted. The moving receiver rejected the carrier, ordinary centered PSK, common component, independent angles, fixed sector, late phase jump and simple counter. A **256-row periodic table** with non-affine sector changes passed 50, 20 and 0 times for two, four and eight sectors. Even 58/64 moving binary injections admitted several orders on A. The receiver cannot establish chaos or deliberate control.

An unknown orientation and rate leave both a global label shift and a linear relabeling unresolved. With the injected bin and order supplied, the [modular second differences](replay.md) of the labels agreed in 96.0%, 87.8% and 73.5% of the 12,032 comparisons per setting at 8×. No sky labels were recovered.

**Scope.** We fitted a constant frequency offset in the receiver frame. Changing Doppler shift, timing error, interference and propagation can defeat this search. The replay adds a component after channelization and assumes the pulse clock. It gives no source flux limit. A second band and an earlier scan remain unused.

## Reproduce

Run `python verify.py` offline to recompute the three searches and all 78 replay settings from the compact reductions. Run `python verify.py --raw` to also hash and reduce the cached ranges. To populate an empty cache use `python archive.py`, `python gate.py` and `python search.py --later` on a fresh output directory containing the code and protocol, or see the cache note below. The [initial plan](plan.json), [pulse lock](gate_lock.json), [receiver lock](first.json), [forecast lock](forecast_lock.json) and [output hashes](results.json) are local integrity checks.

For an existing checkout use `python refill.py` to fetch only the recorded ranges into ignored scratch storage. `python study.py` rebuilds the result tables. Requires NumPy, SciPy and requests. The [plot](figure.py) also uses Matplotlib. Credits and byte layout are in the [acquisition notes](acquisition.md).
