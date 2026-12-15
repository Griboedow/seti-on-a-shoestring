# Can one oscillator setting send any four bits?

**Yes in an ideal model, with a specific vulnerability.** The quadratic map can spell any four requested signs from a single initial condition. Two words differing only in the first bit then follow exactly the same trajectory after that observation. Missing the first reading destroys the bit. We corrected this ambiguity by changing the initial state, without sending a fifth pulse.

![Example words 0010 and 1010 merge after the first step of the original map. A parity choice separates them. Bars compare five encoders on measured pulse backgrounds.](words.png)

## How the correction works

Suppose the four signs are a, b, c and d. Set the initial state as if the trajectory also had to produce the product abcd next. Emit only the first four angles. The magnitude of the fourth tells us which sign would have followed. With the last three readings intact, the receiver now knows b, c, d and abcd, hence a. Any other single missing reading leaves the first angle available. At ideal precision that angle identifies the whole word.

This [revision](parity.md) protects against a **known missing position**. It narrows the initial interval in tent coordinates from 1/16 to 1/32. The receiver needs accurate magnitudes, shared timing and the prescribed code. A digital table of the same sixteen trajectories would work identically.

## Tests on measured angles

We injected all 16 possible words on each of 21 and 13 nonoverlapping blocks of [Nançay peaks](../source_phase/README.md) in FRB 20220912A. Each synthetic rotation affects the individually estimated fraction above the local intensity background. The receiver knows those fractions and uses the same nearest-template rule for all five encoders. It has no baseline measurement of the actual unrotated angle. Commands have the same 8.49° root mean square across words and times. Actuator precision and energy costs are unknown.

| Encoder | B1 intact | B2 intact | B1 one missing | B2 one missing |
|---|---:|---:|---:|---:|
| Independent binary signs | 65.2% | 41.3% | 35.9% | 25.8% |
| Original four-sign map | 65.2% | 59.6% | 50.4% | 48.9% |
| Periodic oscillator | 64.3% | 74.0% | 54.9% | 59.1% |
| Digital cyclic lookahead | 73.8% | 62.5% | 60.0% | 49.2% |
| Map with parity | 73.5% | 76.0% | 63.1% | 63.2% |

Each score is the fraction of **whole words** recovered, with equal credit for tied templates. The missing case averages all four possible positions. The periodic oscillator is initialized once per word too. The cyclic encoder places a copy of the following bit in each magnitude, wrapping at word end. [All original results](summary.csv) · [Revised results](parity_summary.csv)

The [initial comparison](comparison.csv) favored the periodic oscillator over the original map with one erasure. Adding parity then gained 12.7 and 14.3 percentage points over the original, with descriptive paired block intervals of +7.3 to +18.3 and +6.0 to +22.7 points. The gains over the oscillator were 8.2 and 4.1 points, and over the cyclic encoder 3.1 and 14.1. **Neither conventional comparison cleared the five-point requirement on both bursts.** This is an engineering adjustment on the same recordings. There is no independent validation of a communication advantage.

## Precision cost

In [ideal arithmetic](parity_ideal.csv), the revised code distinguished all 16 words after any single erasure. With an [initial-coordinate error](parity_precision.csv) of ±1/128 and no measurement error it still recovered 100%. At ±1/64 it recovered only 82.0%, below the original map's 87.5%. At ±1/32 the revised score was 32.8%. These are deterministic offsets applied in both directions. Initial-coordinate tolerances are different from angular measurement errors.

This study asks how a receiver could read arbitrary bits **if** rotations were imposed. It makes no claim that any of these words were present. Adjacent blocks share some reference bins, and exhaustive placements reuse every event. A real transmitter would need to control a well-separated component and agree with the receiver on the sequence of events.

## Reproduction

Run `python verify.py` offline to recompute the [original](plan.json) and [revised](parity_lock.json) experiments, check the sign construction and distances, and independently decode every local-fraction replay with real Stokes components. Run `python channel.py`, `python parity.py` and `python figure.py` to regenerate the tables and figure. The [initial protocol](protocol.md) and [revision](parity.md) specify comparisons before and after the first replay.

The measurement backgrounds derive from D. M. Hewitt et al., [FRB 20220912A reproduction package](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We grouped the calibrated peak projections and applied synthetic four-angle words with known erasures.
