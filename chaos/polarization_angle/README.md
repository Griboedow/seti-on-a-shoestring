# Can another maser line cancel an unknown receiver rotation?

**Yes, under a specific condition.** If the same unitary transformation acts on both electric-field pairs, the angle between their polarization directions is preserved. At W3(OH) the two OH lines had favorable geometry for a differential switch. Neither of the two frozen clocks repeated. Simulated switches on one frequency were readable, whether the signs came from a chaotic map or an ordinary random generator.

The [previous detector](../clock_phase/README.md) looked for the same change in two bands. A phase switch in the receiver could reproduce it. This time one line supplies a simultaneous reference for the other. We measured the dot product of their normalized Stokes vectors, the cosine of their angle on the Poincaré sphere. This requires neither absolute electric-field phase nor predictable future samples. It does require a common instrument response across the two frequencies, or a calibrated correction.

## Opportunity and observation

We used six additional GBT files for W3 and the offset HIP9480 pointing, nearly 201 MB from 768 bounded ranges. The 2016 records are later portions of the [two-bit scan](../maser_targets/README.md). Each stretch spans 11.285 s. The second and third begin about 113 and 248 s after the first. [File list](files.csv) · [Prediction and references](protocol.md) · [Acquisition lock](lock.json).

The first W3 stretch had mean unit Stokes vector lengths 0.225 and 0.336 at 1665 and 1667 MHz. Their dot product was just 0.0026. Near orthogonality leaves room for a small rotation to produce a measurable change. With independent line fluctuations the expected dot product contains a term C sin θ when the first line's Y phase changes by θ. From the [measured means](geometry.csv), C was 0.0707, 0.0698 and 0.0719 on W3. At the offset pointing its magnitude never reached 0.00004. These values describe the received instrumental basis. They give no evidence of an actuator.

Two receivers tested common boundaries. The instantaneous method takes the dot product first. The other averages vectors over eight integrations (2.80 ms) first, reducing noise but requiring a common basis stable throughout each group. Both use an eight-integration grid. We multiplied signed edge contrast by the square root of the cell count at acquisition to reduce the [preference for long durations](../clock_phase/selection.md).

| Receiver | Frozen duration | Within-cell correlations A, B, C | Edge contrast A, B, C | Larger or equal surrogate maxima B, C |
|---|---:|---|---|---|
| Instantaneous | 22.37 ms | 0.054, −0.031, −0.019 | 0.133, 0.039, −0.012 | 95/199, 158/199 |
| Average first | 44.74 ms | 0.030, 0.159, −0.027 | 0.189, 0.218, −0.078 | 1/199, 194/199 |

The average-first B score is worth separating from a pass. It exceeded 198 of 199 [conditional surrogate maxima](nulls.csv), but its within-cell correlation missed 0.20. One comparison band showed almost as much edge contrast (0.198). C had the opposite sign. Neither receiver met the full rule in any stretch. [All scores](measurements.csv).

## Sensitivity

Each entry counts the right clock and origin with all gates passed out of 64 simulated placements. Both receivers and sign families saw the same measurements.

| Phase change on the first line | Instantaneous, map | Instantaneous, random | Average first, map | Average first, random |
|---|---:|---:|---:|---:|
| ±30° | 2 | 5 | 48 | 43 |
| ±60° | 46 | 46 | 64 | 64 |
| ±90° | 48 | 48 | 64 | 64 |

Averaging first gave 2,652 sign errors in 60,439 later map symbols (4.39%) and 2,713 in the same number of random symbols (4.49%) at ±90°. The initial labels fixed an overall polarity. A quarter-symbol slip eliminated all 64 detections for either receiver. Simple alternating and four-step counters failed. One simulated gain change passed the average-first receiver. [Simulations](challenge.md) · [Results](sensitivity.csv) · [Individual trials](trials.csv).

**What remains ambiguous?** A rotation identical in both bands at each integration cancels exactly in the instantaneous calculation. We checked this on the archived voltages even with rapidly changing transformations mixing X and Y. Averaging first loses that guarantee when rotations change inside a group. No rapid common-switch simulation passed here. A phase fault on the first band alone exactly reproduces the modeled source change for both receivers. A second station or a calibrated, independent polarized signal would be needed to separate these possibilities.

## Replay

Run `python verify.py` offline in the [project environment](../../requirements.txt). The compressed files include sufficient products for the analysis and 512 complex samples per line and receptor per stretch to check the identities directly. For a full replay with raw bytes run `python experiment.py fit check`, `python challenge.py` and `python verify.py --raw --all-trials`. [Sky inputs](plan.json) · [Simulation inputs](challenge.json).
