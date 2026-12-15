# Consecutive giant pulses without calibration pilots

**The pilot-free comparison was weak.** Of 1,094 transitions on new B1937+21 events, 624 (57.0%) gave the expected differential sign. Solving for a whole frame at once gave 562 (51.4%). Neither met the target on both dates. There was no common sequence of opposite states across the two observing bands.

## Why this might work

A [trained filter](../reference_age/README.md) can learn the shape of the scattered wave. But the earlier design reserved three of every four pulses for calibration. Suppose the receiver has no unmodified examples. Instead of learning a template, compare two actual pulse fronts, then compare their delayed tails and combine both overlaps. If the two parts share an excitation and the response stays fixed, the unknown excitation phases cancel twice. An independent sign switch on a tail changes the product's sign. Even successive pulses polarized in different directions can be used if the receiver retains all four cross-products of their two hands. The [derivation and test](protocol.md) give the assumptions.

## Observations

We read the [next 640 events](layout.csv) on each of the same two dates, keeping the 327 and 352 MHz bands. This cost another 450 MB of [bounded archive reads](ranges.csv). Of the 1,280 pulses, 26 had overlapping excerpts and were excluded. All 160 frames retained at least six events. The first usable pulse in each frame sets a reference and carries no differential symbol in this design. That leaves **1,094 possible transitions** (85.5% of the original pulse count). The median frame spanned 4.57 s and 3.03 s respectively. The longest lasted 31.54 s. All event times and frame starts are assumed known.

| Date (MJD) | Method | Positive near-tail signs | Before-pulse comparison | Gain in percentage points, 95% frame bootstrap interval |
|---|---|---:|---:|---:|
| 58245 | Adjacent pairs | 327/554 | 284/554 | +7.8 [1.4, 13.6] |
| 58245 | Joint frame | 288/554 | 288/554 | 0.0 [−5.5, 5.5] |
| 58298 | Adjacent pairs | 297/540 | 290/540 | +1.3 [−4.6, 7.3] |
| 58298 | Joint frame | 274/540 | 281/540 | −1.3 [−7.8, 5.1] |

The first result reached 59.0% positive and 7.8 points over its control, close to the 60% and eight-point cuts. The other date had little advantage. The joint fit can favor internally consistent noise in weak overlaps. Using only two matrix traces in the joint fit was similarly weak. Adjacent frames can share scattering conditions. The intervals describe variation among these frames. [Scores](results.csv) · [Decisions](transitions.csv).

**The two bands agreed on 544 of 1,094 transitions**, about half. Neither date met the coordination rule, including the [comparison conditional on sign counts](agreement.csv). A common reversal of both bands would itself leave their agreement unchanged. Natural propagation alone can give positive transitions.

## Simulated signs and matched comparison

When we reversed the full measured tail of each pulse, all estimated differential signs flipped exactly with the corresponding injected product. The resulting bit accuracy therefore equals the original positive fraction for either chaotic-map or independent random signs. This algebraic equality gives no independent replication. [One-band, one-hand and random-phase controls](injections.csv) check the effect of breaking the idealization. A real transmitter would need selective access to the delayed wave.

In a [matched comparison](comparison.md) we reserved the first three frames out of four for ordinary calibration. That left 314 test pulses, with 251/314 correct [absolute signs](pilot_events.csv) in an ideal sign replay. Multiplying neighboring decisions gave the following counts on identical [test transitions](matched.csv).

| Receiver | MJD 58245 | MJD 58298 | Combined |
|---|---:|---:|---:|
| Calibrated filter, then difference | 85/138 | 91/136 | 176/274 (64.2%) |
| Direct adjacent overlaps | 85/138 | 69/136 | 154/274 (56.2%) |
| Joint pilot-free frame | 68/138 | 61/136 | 129/274 (47.1%) |

The pilot receiver tied the adjacent method on one date and won on the other. It had cleaner estimates but many fewer available symbols. These results do not give a capacity, a guaranteed data rate or a unique benefit from deterministic chaos.

## Replay

The examples, overlaps and derived tables use Nikhil Mahajan's [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We extracted short windows, calculated cross-event products and added the simulated controls.

Run `python verify.py` offline to recompute the decisions from [complex overlaps](overlaps.npz), compare [raw examples](examples.npz), and audit timing, paired controls and reversals. The [local lock](plan.json) covers the original test. The additional comparison was specified separately. For a full replay with the [repository environment](../../requirements.txt), run `python get_ranges.py`, `python evaluate.py`, `python comparison.py`, then `python verify.py --raw`. The download reuses the [preceding compressed prefixes](../reference_age/README.md#reproduction) and extends their local cache. No serialized archive code is executed.
