# Why packet timing survives one kind of loss

In the [negative doubler](../kick_reference/negative.md) a displacement u[t] enters just before the state update x[t+1] = −2(x[t]+u[t]) modulo 2π. Once per P native ticks, u[Pk+1] = s[k]δ with δ = π/32. The receiver sees x plus an unknown offset, a constant phase slope and independent Gaussian angle errors with SD σ = π/64. For actual native times t,t+1,t+3 the contrast R[t] = 2y[t]−3y[t+1]+y[t+3] cancels the affine trend and initial phase.

```
R[t] = −2u[t] + 4u[t+1] − 2u[t+2] + 2ε[t] − 3ε[t+1] + ε[t+3].
```

In the absence of noise, −cos(8R) is 1 on true starts, 0 one tick either side and −1 elsewhere. Its mean at each position is attenuated by exp(−448σ²) = 0.33977. Each candidate reads only three positions. A blind search on a complete record can visit the actual fourth, third or any other position under a competing hypothesis. The compacted test actually removes the third reading in every packet before acquisition.

For general integer spacings 0 < a < b the initial-state coefficient in the same contrast is 2−3(−2)ᵃ+(−2)ᵇ. It cannot vanish for a ≥ 2 because it equals 2 modulo 4. If a = 1, cancellation forces b = 3. Thus triples in a compacted record still expose the right timing when a candidate uses the three consecutive delivered positions corresponding to actual times 0,1,3. Other spacings retain an integer multiple of an initially uniform phase. This gives a uniform marginal conditional on any fixed command history. It does not imply independence of overlapping candidates. Without the proposed dynamics and deletion model, an ordered list need not identify the original physical sampling times.

## Why the mean loses

For a candidate at delivered stride Q and a competitor at 2Q, the original set of starts partitions into two valid subsets. Their count-weighted average score is exactly the original mean. Unless they tie, one of the two scores is strictly greater. This holds even with noise. It is not a finite-sample fluctuation that disappears with more observations. The same argument applies to larger multiples. The [receiver](receiver.py) ranks by the sum divided by √n. For clean positive equal means, doubling Q then loses roughly a factor √2. This does not guarantee success on arbitrary mixtures or noise.

We checked delivered-stride aliases after the run. Each listed mean-only winner used the correct format and a proper subset of the true starts.

| Format | True P | Delivered stride Q | Selected strides and counts |
|---|---:|---:|---|
| Full | 4 | 4 | 8 in 21 trials, 12 in 43 |
| Compacted | 4 | 3 | 6 in 16 trials, 9 in 48 |
| Full | 6 | 6 | 12 in 64 trials |
| Compacted | 6 | 5 | 10 in 64 trials |

The `mean_multiple` column in [clocks.csv](clocks.csv) counts multiples of **native** P. In compacted data the aliases above are multiples of P−1, corresponding to candidate P = 7, 10 or 11. At true P = 8 the tested range omits every longer multiple in both formats. The mean-only and normalized rules each found 63/64 exact initial clocks in each format there.

## Why the sign reverses

One unmarked deletion moves all later packet starts one delivered position earlier. With no repair the full reader now starts at native slot 1. Its residual has mean −2s[k]δ instead of +4s[k]δ, with the same variance 14σ². The [wrapped Gaussian formula](../kick_reference/theory.md) then predicts 14.25% raw accuracy instead of 98.37%. The compacted reader now uses native times 1,3,4. The state coefficient relative to the first of those times is −18, so the raw sign is uninformative for an ideal uniform initial state. These raw rates use the correct pre-slip clock even when acquisition failed. An implementation retaining the validation gates would reject almost all such streams. One of 64 full P = 4 slipped trials still passed the phase gates at the wrong offset.

An unmarked loss is injected at the beginning of the reserved block. On every trial, clean or perturbed, the tracker compares its original offset to the one-earlier offset on that block. It gets neither a loss indicator nor any sign labels. The test establishes recovery given time to observe the new clock. It does not reconstruct the dropped sample, locate a change inside a message, or handle arbitrary insertion and deletion patterns. Every missed clock receives zero usable signs. The denominator for throughput is elapsed native ticks in all three blocks, including the omitted readings.

## Exact imitation

For G = −2 and alternating signs, begin at x[0] = −G^(P−1)δ/(1+G^P). Propagating one packet gives x[P] = −x[0]. The next packet returns to x[0]. A fixed table of 2P values can therefore be emitted without any state evolution. Every noise-free absolute residual on the native grid equals the one from arbitrary payload signs. The periodic control's accepted full counts at P = 4, 6, 8 were 60, 54, 48 of 64. Acceptance includes wrong clock estimates. A specific period is testable by comparing later signs to its predictions. Freshness or intent does not follow from the failure of any finite collection of periodic hypotheses.

## Reproduce

Run `python -B verify.py` here with Python 3.10+ and NumPy. It verifies the [implementation digest](plan.json) and [result digests](results.json), checks noise-free timing and polarity at every tested offset, and replays all summaries including the stored simulated trajectory. No network or GPU is required. `python -B study.py --ideal` checks the ideal records alone. `frozen_detected` counts both phase checks without inspecting truth. `frozen_exact` also requires the correct clock. `tracked` columns allow the one-offset comparison. `oracle` counts use the pre-slip timing independent of acquisition.

With SciPy, `python -B verify.py --cpu` independently integrates 16 selected one-step transitions from the saved states using the [dimensional solver](../pump_window/adaptive.py). The maximum phase difference was 0.000300 rad. The stored simulation used the [selected setting](../pump_window/choice.json), 128 integration steps per base period and a GTX 1080 with PyOpenCL 2026.1.5. All 4,160 radii exceeded 0.1. To generate a fresh path in a separate copy where `pump.npz` is absent, use `python -B pump.py --generate` with that study's GPU requirements. Extended trajectories can diverge across devices. The pinned replay uses the original path and tests short integrations independently.
