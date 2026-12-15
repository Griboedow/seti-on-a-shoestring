# Which design can use the rest of the train?

Both transmitters receive the same independent fair inputs. One sign s per four ticks, one displacement sδ per sign, δ = π/32. Both decoders may keep the full record, with independent Gaussian measurement errors of standard deviation σ = δ/2 before wrapping. We delete slot 2 from every packet. Each train has an unknown constant and linear phase drift. This is the [declared comparison](protocol.md).

## An upper bound for negative doubling

Fix a sign read at time t = 4k+1 just before its command. Pair a positive-command history with a negative-command history that has the same other commands, offsets and slopes. Shift the negative history's initial phase by

    2δ (−2)^(−t)  modulo 2π.

The continuous uniform prior on initial phase is invariant under this translation. The two histories are equiprobable. Up through tick t, the phase difference at tick j is 2δ (−2)^(j−t) modulo 2π. At tick t it is exactly 2δ. The opposite inputs cancel that difference, and from t+1 onward the states are **identical**, including any observed future. This argument uses the order of kick and update. It does not depend on numerically propagating a tiny initial displacement.

Give an estimator the unordered pair represented by the positive path's initial state, all other commands and all nuisance parameters. It still has to choose between equally likely alternatives. Also give it unwrapped measurements with the means lifted to the differences above. Reducing these observations modulo 2π recovers the original data. Discriminating two known equal-covariance Gaussian means with Euclidean separation d has success Φ(d/(2σ)), by projection on their difference. No decoder using the original measurements can do better.

Counting back from t, observations exist at lags 0,1,2 then 4,5,6 and so on. The train start only shortens this list. Thus

    [d/(2δ)]² ≤ (1 + 1/4 + 1/16) / (1 − 1/256) = 112/85.
    P(correct) ≤ Φ((δ/σ) √(112/85)) = 0.9891556588.

The bound applies to each bit, hence also the mean over scheduled bits. In this fixed system extra future measurements cannot resolve the paired ambiguity. Revealing the actual initial state separately, restricting the prior to a known discrete seed list, observing the command itself, adding an amplitude channel or allowing a different modulation invalidates the pairing.

## A constructive passive receiver

An early kick persists. Start with the one pre-command observation at t=0. Each complete post-command plateau k contains ticks 4k+1, 4k+3, 4k+4. The last plateau contains just 4N−3 and 4N−1. Fit a shared slope to all measurements after subtracting their respective plateau means. Difference adjacent plateau means after the slope correction. Every command, including both endpoints, is charged.

To unwrap without knowing the slope, take the wrapped difference between the first two reads as a provisional slope. Subtract that slope times each observed tick gap, wrap each residual difference and cumulatively sum. If every absolute error is below 0.45 radians, then for gaps of at most two ticks the magnitude of the true residual difference is below

    6 × 0.45 + 3δ < π.

This uses at most two individual errors from the new difference, twice two from the provisional slope, one new kick and twice the first kick. The slope error is then just a common linear term removed by regression. The probability of any violation is at most 6N Φ(−0.45/σ), below 10⁻¹⁴ even for 4,096 packets. Subtract this bound from the unwrapped success probability. No independence of the unwrap event and final decision is assumed.

For a three-read plateau the within-group squared time deviations sum to 14/3. For the last two reads they sum to 2. Thus the slope fit has total squared time deviations T = (N−1)14/3 + 2. Its noise is independent of every group mean since the weights sum to zero within each group. Write v for the variance of a step estimate in units of σ². For N ≥ 2,

| Step | Adjacent group sizes | Mean time gap | v |
|---|---|---:|---|
| First | 1, 3 | 8/3 | 4/3 + 64/(9T) |
| Interior | 3, 3 | 4 | 2/3 + 16/T |
| Last | 3, 2 | 10/3 | 5/6 + 100/(9T) |

Each unwrapped success probability is Φ(δ/(σ√v)). Average these with counts 1, N−2, 1. For a single packet the two group sizes are 1 and 2, the mean time gap is 2, T = 2 and v = 7/2. This gives the earlier 85.75%. As N increases the unwrapped interior score tends to 99.285%. The finite guarantee uses the unwrap penalty above.

## Checking the narrow crossing

At N = 47 the constructed mean is 0.9890870503. At N = 48 it is 0.9891694524, just 0.00001379 above the doubler bound. The threshold is based on the analytic scores. Finite simulated counts alone cannot resolve it. [The verifier](verify.py) independently evaluates the three boundary terms and the bound using rational enclosures for the square roots and alternating integrals of the Gaussian kernel. It also checks all lengths through 4,096 numerically. A different passive decoder might cross earlier.
