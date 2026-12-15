# Symmetries, alternatives and finite precision

## Equivalence with an earlier rule

Put xₙ = (kₙ+uₙ)/M. Then xₙ₊₁ = 2xₙ + jₙ/M modulo one with jₙ = kₙ₊₁−2kₙ−floor(2uₙ) modulo M. For every fixed u₀ and k₀ this is a triangular bijection between subsequent sector labels and innovations j. Independent fair labels give independent uniform innovations. At M=2 this is the [existing burst timing rule](../burst_timing/protocol.md) in another observable. We skip a duplicate waiting-time search. The distinct measurements here concern recovery of **sector labels**, sector width and a continuous phase reference, harmonic ambiguity and measured angular errors. Treating the map itself as a new way to recognize intelligent systems would be wrong.

## Which labels are observable?

With h = 2π/M let the actual reference drift as α+nβ. The exact transformation

`(α, β, kₙ) → (α + a h, β + b h, kₙ − a − b n mod M)`

changes no transmitted angle. With independent uniform payloads there are M² equivalent offset and slope labels. A prior slope range narrower than h rules out the slope copies. Two known labels separated by d cells leave gcd(d,M) choices for the slope. Adjacent labels resolve both ambiguities. A holder of the labels up to these offsets can still read second differences kₙ₊₂−2kₙ₊₁+kₙ modulo M. A global ambiguity cannot be discovered by collecting more independent unknown symbols.

For L consecutive first products the coherent magnitude under a residual slope β is |sin(LMβ/2)/(L sin(Mβ/2))| with the limit one at multiples of 2π/M. Test β=2π/(LM) on 400 calibration samples (L=399), and test β shifted by ±h. The statistic tests coherence with the selected reference, including its frame of motion.

## Uncertainty without independence of overlapping products

Let v=M²σ² for independent, zero-mean Gaussian phase errors. After removing the correct axis and slope, each noisy first product D has unit magnitude and mean ρ=exp(−5v/2). Adjacent products use one common error sample. In Dₙ conj(Dₙ₊₁) the coefficients are 2, −3 and 1, giving mean exp(−7v). At greater separation the errors are independent. The resulting exact complex variance of the average of L terms is

`E |mean(D) − ρ|² = (1 − exp(−5v))/L + 2(L−1)(exp(−7v) − exp(−5v))/L².`

For 0 < δ ≤ π/2, angular error at least δ requires distance at least ρ sin(δ) from the true mean. The variance divided by ρ² sin²(δ), capped at one, bounds the failure probability. This may be conservative. It assumes independent measurement errors and the correct order. Check the variance against 4,096 draws for each of the nine positive-noise settings. Use a 10% relative tolerance as a simulation diagnostic.

## A generator with no expanding oscillator

The periodic control uses [de Bruijn's construction](https://pure.tue.nl/ws/portalfiles/portal/4442708/597473.pdf). In a noiseless record of N≥3 consecutive samples at known order, the first two products determine offset and slope modulo h. With one of the M² conventions fixed, flooring the corrected angle in sector units determines each label uniquely. The N−2 modular second differences form a complete invariant. Given any such differences and any two starting labels, the recurrence determines the whole label sequence. Thus exactly (N−2) log₂ M bits of the finite label string remain observable without external phase or slope. This counts labels, with no allowance for noise or unknown symbol sampling.

Finite binary arithmetic alone does not sustain the doubling trajectory. Starting with B fractional bits loses the last one after B doublings. Generate partial trajectories from a fresh stream of digits. In addition to the controls in the [plan](protocol.md), test a clocked deterministic 256-row table using a binary de Bruijn cycle of order eight, followed cyclically. Each eight-bit prefix occurs exactly once in a period. Treat each circular rotation as the head of a periodic binary fractional expansion, using 52 bits in the numerical calculation. Change the sector label only on each wrap through the 256 entries. A repeated lookup table can pass the coherence test. Also test a version of that same table with fresh random sectors. The distinction between stationary periodic state, new data and expanding autonomous dynamics is essential.

For the repeated 31-digit orbit use the fixed binary word 1001101110001010100111100010110 with a random starting rotation. Use one paired noise realization, new payload and one initial axis for each (order, trial), scaling that realization across Gaussian settings. For independent record replays keep the same trial numbers. At known M report correct sector symbols and exact agreement of modular second differences on the 600 validation samples. The latter is a way to score data unaffected by either label ambiguity. A successful combination means exact order transfer and at least 90% correct sector symbols under the nearest global label convention. No calibrated result implies an unknown physical implementation.
