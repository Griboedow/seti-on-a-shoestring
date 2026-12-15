# Does a sector grid recur in the voltage of B1642−03?

**One frequency passed the first 32 rotations. It failed both later blocks.** The [frozen test](protocol.md) reused the G/H/I voltages of the [earlier increment study](../pulsar_map/README.md). Here the measured quantity was the argument θ of each complex Fourier coefficient itself. A pulse supplied the sampling clock only. The receiver had no known phase symbols, absolute carrier timing or reference to the stellar surface.

For z = exp(imθ), a doubling fractional phase within one of m sectors predicts a constant axis φ in zₙ² conj(zₙ₊₁) and 3φ in zₙ⁴ conj(zₙ₊₂). We determined φ from G alone. Each 32-spin block gave 31 one-step and 30 two-step pairs. No pair spanned a gap. Each gate lasted 13.1072 ms per channel, totaling 1.258 s per gate per channel over 96 rotations.

## The recorded sky

G qualified 758 of 207,360 bins by power and channel mask. Of 12,128 bin/order combinations, 37 passed both projections, eight also beat the half-spin comparison, and one passed all dispersion checks. The [only forecast](forecast.json) was **order 11 at 434.376572 MHz**. The projections had to reach 0.35 and 0.18 respectively and exceed the corresponding comparison magnitude by 0.15.

| Block | On/off power ≥2 | One step | Off magnitude | Two steps | Off magnitude |
|---|---:|---:|---:|---:|---:|
| G | 2.035 | 0.390 | 0.220 | 0.229 | 0.058 |
| H | 1.061 | 0.041 | 0.256 | −0.010 | 0.131 |
| I | 0.916 | −0.082 | 0.232 | −0.115 | 0.071 |

Only one bin met the power cut through I. **No order at any G bin retained both projections even through H**, irrespective of later power. In an [exploratory control](audit.md) applying one shared permutation of the 32 G spins to both gates and all frequencies, 253/256 permutations produced a survivor and 222/256 matched or exceeded the observed winning projection. This is a descriptive benchmark. Time structure can violate exchangeability. [All cuts](attrition.csv) · [Block statistics](sky.csv)

## How much could this rule see?

We added one complex component at a time to the same 64 measured backgrounds using four schedules each, with the original strongest other bin competing. Amplitude is relative to the G coarse-channel off-gate RMS. Each entry counts exact bin and order transfers out of 256 [replays](sensitivity.csv). These are repeated backgrounds and hypothetical signals added after channelization.

| Sectors | 2× | 4× | 8× | 16× |
|---:|---:|---:|---:|---:|
| 2 | 0 | 13 | 105 | 124 |
| 4 | 0 | 0 | 16 | 106 |
| 8 | 0 | 0 | 0 | 22 |

The high powers amplify phase errors. In a separate [order-11 audit](audit.json) after seeing G, exact recovery rose from 0/256 at 8× to 5/256 at 16×, 87/256 at 32× and 114/256 at 64×. At 64× all 256 met power, projection and comparison thresholds, but only 116 met the three angular-width checks in all blocks and 114 passed the raw-angle check. Short records impose a large cost.

* At 8× a doubling trajectory confined to a single sector passed the powered-angle width and preceding cuts 114, 18 and 1 times at orders 2, 4 and 8. The extra raw-angle concentration veto rejected every one. A carrier, centered PSK, independent angles and a component common to both gates gave no transfers.
* A **deterministic 256-row clock table** without external data passed at the exact order 24, 7 and 1 times. Multiples also imitate a grid. For two sectors at 16×, 217/256 trials at the injected bin admitted multiple orders on G. Of 141 transfers, 17 were higher multiples. At 8× two transfers survived an axis shift in I, both at higher multiples of two.
* With the true bin, order and one global label choice supplied, sector agreement at 8× was 98.0%, 95.2% and 89.3% over all 16,384 H/I labels per setting. Ordinary centered PSK with its own reader scored 16,384, 16,384 and 16,383 correct. The simulator supplied those labels. The astronomical test recovered no symbols.

The negative result concerns a stationary receiver-frame grid in a narrow bin. Source motion, sampling errors, propagation, interference and an unmodeled carrier slope can erase or imitate structure. These blocks share one recording and were used previously. No new sky exposure or general upper limit follows.

## Reproduce

Run `python verify.py` for all sky scores, replays and exploratory checks offline. Use `python verify.py --raw` to also hash 192 existing cached ranges and repeat channelization, masking and extraction. See [cache instructions](../pulsar_map/README.md). Requires NumPy, pandas, SciPy and requests. The [plan](plan.json) precedes the [G lock](lock.json) and [results](outputs.json). These are local integrity checks. The [additional plan](audit_plan.json) follows the initial results.

[G.npz](G.npz) contains G bin power ratios, coarse off powers, qualifying indices and their complex coefficients. [HI.npz](HI.npz) has the same positions on H and I. Each field is indexed by bin, gate (on, off), then spin. The 64 replay backgrounds are already in the sibling study. Credit to Clubdag, [CAMRAS Dwingeloo, 2023-01-08](https://data.camras.nl/pulsars/2023-01-08_1328_B1642-03.sigmf-meta), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived by dispersion alignment, windowing, Fourier analysis and fractional start correction.
