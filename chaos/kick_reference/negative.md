# Negative doubling can skip the third reading

The [first result](theory.md) suggests a stronger comparison. A phase conjugator beat positive expansion at the readout-only benchmark. We therefore compared negative doubling with **all eight fixed schedules** of rotations and conjugations. We identified the zero coefficient and inspected the schedule projections before writing the [follow-up plan](followup.md). The [local digest](followup.json) preceded the independent checker. This is a calculation on a model.

## Why read 2 can be missing

Use the [same four equally spaced times](theory.md), numbered 0, 1, 2, 3. Set G = −2 and apply one signed phase displacement d = ±δ just after read 1, before the next operation. The observable is

```
R = 2y₀ − 3y₁ + y₃ = 4d + ν₀ − 2ν₁ + ν₂ + 2ε₀ − 3ε₁ + ε₃   (mod 2π).
```

In the expansion of (E−1)²(E+2) the E² coefficient vanishes. The unknown initial phase, receiver offset, drift and constant drive all cancel. A detector can use the sign of sin R for 0 < 4δ < π. The **state still advances twice** from read 1 to read 3. A lost update, an unknown index shift or a reset is different from an erased reading. With all four readings R is already a maximal invariant, so removing read 2 costs no information under the nuisance assumptions. If the receiver knows the initial state or drift, it can have additional information.

Negative doubling has direct physical precedent. [A. S. Kuznetsov, S. P. Kuznetsov and I. R. Sataev, *Technical Physics* **55**, 1707 (2010)](https://doi.org/10.1134/S1063784210120017) derive φ′ = −2φ − π/2 for a pumped pair of oscillators in their [reduced phase model, Eq. (9)](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=3). Their full four-stage equations give an approximate phase map when sampled at pump switch-off (Fig. 2a). The fixed shift cancels in R. The additional question here is whether a bounded input can be read after losing one observation.

One physical illustration is to double a tone's phase and mix cos(2ωt+2x) with cos(3ωt+c). The difference-frequency component is proportional to cos(ωt+c−2x). A loop would have to select that component, carry it into the next interval and keep the pump phase under control. [Phase doubling](https://doi.org/10.1103/PhysRevLett.95.144101) and [microwave phase conjugation](https://scholars.lib.ntu.edu.tw/server/api/core/bitstreams/9590baa1-9f8b-4c33-8efc-317600aeac69/content) motivate the operations. This ideal loop is a proposed model. Its power, stability and conversion efficiency are unmeasured.

## A bound for every predetermined isometry

Allow a different phase operation x ↦ gⱼ x + cⱼ at every transition, with gⱼ = ±1. The schedule and any known offsets are the same for either message. The two codewords may have different kick times or different displacements with |d| ≤ δ. Preserve the unknown initial phase and receiver offset and slope. This includes arbitrary known cⱼ, which can be subtracted before decoding. A second case adds the same unknown c after every transition.

Let v = (1, g₀, g₀g₁, g₀g₁g₂) be the coefficient of the unknown initial phase. A unit kick just after read p changes read j by sⱼ = 0 for j ≤ p and sⱼ = vⱼ/vₚ for j > p. Subtract the nuisance vector v/(2vₚ). **Every entry remaining has absolute value 1/2.** Three conclusions follow.

1. The Euclidean length after projecting off all nuisances is at most 1. Any two allowed codewords are at distance at most 2δ. The [unwrapped Gaussian bound](theory.md) therefore limits every decoder to Φ(δ/σ) under independent readout noise and no process noise. The all-conjugating middle kick attains that distance before wrapping. Unknown shared drive can only lower this ceiling.
2. With adversarial readout error b ≥ δ/2, each codeword can be moved to the same observation by varying initial phase and errors. The all-conjugating middle kick guarantees recovery below this threshold at the benchmark. For negative doubling the signal is 4δ and the sum of absolute coefficients is 6. It tolerates b < 2δ/3 for δ ≤ π/8. With bounded post-update errors |νⱼ| ≤ a its exact guarantee becomes 6b + 4a < 4δ.
3. This comparison permits no additional actuator whose schedule carries the bit. If message zero selects +++ and message one selects −−−, even without a kick and with cⱼ = 0, the first second difference is respectively zero and 4x₀ modulo one turn. For continuous uniform x₀ these can be distinguished almost surely without noise. Selecting an operation according to the message is a real communication resource.

## The erased comparison is sharper

With just times 0, 1, 3, removing the unknown offset and slope leaves the single primitive integer contrast w = (2, −3, 1). The coefficient of the last reading is 1, so a phase difference with equal contrast is realizable by an affine shift modulo one turn. Any additional unknown with nonzero coefficient in this contrast fills the circle. An unrestricted initial phase therefore eliminates all information unless

```
2v₀ − 3v₁ + v₃ = 0.
```

For vⱼ = ±1 this requires v₀ = v₁ = v₃. Only +++ and +−− satisfy it. With an unknown shared additive drive, +−− has drive coefficient −2 and also fails. For the surviving schedules, the first kick has absolute response 2δ and the other timings at most δ. The earliest ±δ passive kick attains the largest separation.

As a corollary, for any constant integer multiplier G the coefficient of the unknown initial phase in this contrast is 2−3G+G³ = (G−1)²(G+2). Only rotation and negative doubling survive. Losing read 2 leaves a centered G = 4 or G = −1 code at chance under uniform nuisance, although both perform well with four reads. A centered rotation gives half the earliest rotation's displacement in the contrast. Conversely, if the actuator budget were relaxed, a passive first kick of −2d would give exactly the same erased contrast as the negative doubler's middle kick of d. The erased observation cannot establish which device was present.

For a common Gaussian readout covariance Σ at times 0, 1, 3 and independent equal-variance Gaussian disturbances vₚᵣ after each update, both the passive and negative-doubling contrasts have variance

```
s² = wᵀΣw + 6vₚᵣ.
```

The process coefficients are (−2,1,1) for +++, (−2,−1,1) for +−− and (1,−2,1) for negative doubling. All three have squared norm 6. If P(m,s) is the wrapped probability in [the derivation](theory.md), the exact best fixed isometry gives P(2δ,s) and negative doubling gives P(4δ,s). For 0 < δ ≤ π/8 and 0 < s < ∞ the latter is strictly larger. The derivative in m is f(m) − f(π−m) for the centered wrapped density f. It is positive up to π/2. The comparison can become arbitrarily small at high noise. Noise before multiplication has a different variance and need not preserve the ordering.

## Independent numerical checks

Each entry is the maximum squared length of a projected unit kick. The [checker](negative.py) uses rational arithmetic, testing every pair including a zero kick. A zero means the nuisance directions span the entire observation space. Known and shared columns refer to the drive offsets. The receiver always lacks its own phase and slope.

| Schedule | Four, known | Four, shared | Erased, known | Erased, shared |
|---|---:|---:|---:|---:|
| +++ | 3/10 | 3/10 | 2/7 | 2/7 |
| ++− | 1/6 | 1/6 | 0 | 0 |
| +−+ | 1/4 | 1/4 | 0 | 0 |
| +−− | 2/7 | 0 | 2/7 | 0 |
| −++ | 1/6 | 1/6 | 0 | 0 |
| −+− | 4/5 | 0 | 0 | 0 |
| −−+ | 2/7 | 0 | 0 | 0 |
| −−− | 1 | 1 | 0 | 0 |
| Negative doubling | 8/7 | 8/7 | 8/7 | 8/7 |

With δ = π/32 and σ = π/64, negative doubling succeeds **98.3745%** of the time. The ceiling for all four readings with fixed isometries is 97.7250%. After erasing read 2, the best fixed isometry gives 85.7475%. The difference after erasure is 12.627 percentage points. At post-update disturbance SD σ the respective erased results become 96.3181% and 81.4453%. At 4σ they become 77.7200% and 64.8541%. These probabilities describe one isolated bit under the specified nuisance and noise laws. They give no evidence for a chaotic source or for an actual phase actuator.
