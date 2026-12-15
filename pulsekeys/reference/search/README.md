# Finding the boundary and reading the bits

The [timing search](../protocol.md) found no qualifying source. The [recovery experiment](../recovery-plan.md) tested what that means for a real background by adding 256 synthetic messages at each of four contrast amplitudes. We sampled 64 pulsars by hash and used four messages per observation. Those trials share noise and are not independent observations of the sky.

## Blind search

| Added contrast | Correct phase, full record | Correct phase, first half only | Passed full source screen | Unrelated control passed |
|---|---:|---:|---:|---:|
| 0.5× | 26/256 | 20/256 | 0/256 | 0/256 |
| 1× | 224/256 | 156/256 | 21/256 | 0/256 |
| 1.5× | 255/256 | 231/256 | 94/256 | 0/256 |
| 2× | 255/256 | 247/256 | 126/256 | 0/256 |

One amplitude unit is 1.4826 times the median absolute deviation of the clean gate difference. Each reference and its copy receive that amplitude. The control keeps the timing and magnitudes but draws independent signs for the copies. All 32 phases compete on every null draw. For 657 targets a passing result must rank first or second among 65,536 values. Correct alignment alone is insufficient. The test also requires positive evidence in both halves and a higher score than at a separation of two rotations.

## Decoding with known timing

The comparison uses identical received signals. One receiver multiplies the reference and the copy. The other ignores the reference and supplies the sign it infers locally. We flipped independent fractions of those local signs. Neither experiment changes the received reference.

| Added contrast | Sent reference | Perfect local key | 12.5% disagreement | 25% disagreement | 50% disagreement |
|---|---:|---:|---:|---:|---:|
| 0.5× | 72.0% | 91.2% | 83.2% | 73.6% | 48.8% |
| 1× | 95.1% | 99.3% | 95.4% | 85.1% | 49.1% |
| 1.5× | 99.3% | 99.8% | 98.1% | 89.4% | 49.6% |
| 2× | 99.6% | 99.9% | 98.9% | 91.0% | 49.8% |

Each cell scores the same 4,074 bits in the later portions of the records. The reference decoder has no input for a locally estimated key, so its invariance to local errors is built in. It pays for that property through noise in the reference measurement. With a good local key the local decoder can be better.

When timing had to be inferred from the first half, the 1× trials retained 2,525 subsequent bits with the correct phase. Of those, 2,399 were read correctly. Counting the rest as erasures left **58.9% of all 4,074 bits** correctly recovered. No astronomical transmission was decoded.

## Audit trail

- [Design trials](design.json) use 320 Gaussian backgrounds with 1,024 rotations per amplitude. At one noise scale the Thue–Morse signs recovered 283 exact offsets against 259 for four positive then four negative signs and 199 for a constant pattern.
- [Timing scores](scores.csv) and [totals](summary.json) use the measured gate differences. The [receiver](clock.py) subtracts each word's first counterpart before demeaning to make identical floating-point words cancel exactly. The [direct audit](independent.py) computes every pair of distinct positions explicitly.
- [Trial records](injections.csv) and [recovery totals](recovery.json) distinguish the planted phase, phase selected on the full and training records, source decision, bit credits and erasures. Early termination only applies after a simulated trial cannot pass.
- The [noise controls](../controls/README.md) cover six background models. Absolute flux, propagation and errors in the doublet separation remain uncalibrated. A different sequence or block length may be missed.

To replay from the saved windows, run `python survey.py`, `python recovery.py` and `python figure.py` here. For an independent check use `python verify.py --full`. Run `python design.py` to repeat template selection on synthetic data.
