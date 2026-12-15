# Can a clock be distinguished from a correlation time?

A smooth, clock-free phase path fooled the [moving-path search](../drifting_echo/stress.md) in 24 of 96 constructed examples. [Ciblat et al.](https://perso.telecom-paristech.fr/ciblat/docs_recherche/articles/ieee_it_jui_2002.pdf) use cyclic correlation to measure a symbol rate. Our [earlier intensity tests](../blind_radio/protocol.md) looked for repeated amplitude halves. Here the new prediction is a discontinuity in **the covariance of the derotated delayed field products** across independently fitted boundaries, even when the direct intensity never repeats. This is a new receiver benchmark, with no new sky measurements.

## Fixed design before running the new examples

Use the identical [tracker](../drifting_echo/detector.py) and [three-stretch simulations](../drifting_echo/simulate.py), now on 24 previously unused seeds per 2017 spectral model (indices 60–83). Keep the original three-stretch gate, including independent agreement on duration. Compare chaotic and random signed paths at field amplitudes 0.20, 0.40 and 0.80. Use the same novelty checks on the following independent content controls at amplitude 0.40.

* A steady path, a path modulated by a smooth sine, a clock-free random phase with no reversals, a smooth Gaussian multiplier and its bounded version.
* The original eight-step repeating timer and an autonomous binary Thue–Morse sequence with no external input. Use parity of the number of set bits of the counter, allowing a different initial counter position in each stretch. A simple short-period veto need not reject this deterministic sequence.
* A no-copy control. Include a clock with independent symbol probability of one equal to 0.8, to measure the price of the sign-balance condition.

## Independent boundary check

The fitted frequency, lag and width come from the original receiver and may use the entire stretch. Estimate the **boundary alignment alone** on the first half of each derotated real product stream, at the nominated width, with no use of true timing. Keep that alignment fixed on the second half. Use complete symbols. Subtract the second-half mean and average each half-symbol separately. Let a and b be the two sequences of half-symbol means. Measure C₀ = cor(aᵢ,bᵢ), C₁ = cor(bᵢ,aᵢ₊₁). The time separation is the same. Independent rectangular signs should give C₀ > C₁. Smooth stationary fluctuations have no preferred boundary and should give roughly equal values.

Require C₀ ≥ 0.25, C₀ − C₁ ≥ 0.20 and |C₁| ≤ 0.25 in **each** stretch in addition to the earlier gate. Then veto a simple repeated pattern if the magnitude of the correlation of the full-symbol averages at any integer lag from 1 to 16 reaches 0.60 in any stretch. Report the two cuts separately. Short sequences, timing errors, gain variation, clock drift and deliberately dependent data can reduce sensitivity. These cuts are engineering benchmarks with no interpretation as significance levels.

## One unavoidable degeneracy

A successful clock test cannot establish external information. A self-contained counter or a deterministic chaotic sequence can be emitted as if it were a payload. A receiver must test an additional, externally meaningful prediction to distinguish those physical histories. Retain every false match and report whether it used the right duration. Do not rank clock-free controls as decoded messages.
