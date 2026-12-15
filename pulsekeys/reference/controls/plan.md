# Synthetic null calibration

Before generating the trials, fix 2,048 independent series of 1,024 rotations per condition. Apply the [locked clock](../protocol.md) unchanged at lags one and two, with the same 4,095 phase draws for both lags. This checks the exact rank resolution used for the population count. It does not calibrate the far tail of the 65,535-draw individual screen.

All series start from independent standard normal samples. There are no transmitted doublets. Use six conditions.

1. White noise.
2. Stationary AR(1) with coefficient 0.85 and unit marginal variance. Start from an independent standard normal value.
3. Intermittent high variance. Independently at each rotation start a burst with probability 0.006. A burst multiplies the noise standard deviation by 10 for 8 rotations. Overlaps keep a factor of 10 and the final burst can be truncated.
4. Periodic gain. Multiply by 1 + 0.8 cos(2πt/32 + φ), with one uniform phase in [0, 2π) per series.
5. Detuned gain. Use the same rule with period 37.
6. Static periodic background. Add a repeating vector of 32 independent Gaussian values, centered and scaled to unit RMS once per series.

Use PCG64 with the first eight SHA-256 digest bytes, big endian. For each identifier `synthetic/{case}/{index:04d}` with zero-based index use the seed prefixes `ref-null-v1/` for the noise and `ref-clock-v1/` for the shifts. Case names in order are `white`, `ar85`, `bursts`, `gain32`, `gain37`, `fixed32`.

Rank the observed maximum among itself and all draws, counting equal or larger values within 1e-12. For each condition and lag count ranks ≤ 40 and ≤ 204 of 4,096 (nominal 1% and 5%). Compare to the corresponding discrete probabilities 40/4,096 and 204/4,096. Report descriptive 95% Wilson intervals and one-sided binomial excess probabilities with Bonferroni correction across all 24 comparisons. Flag excess at adjusted p ≤ 0.05. Keep every condition and both lags regardless of outcome. A finite null suite cannot establish general exchangeability of astronomical backgrounds.
