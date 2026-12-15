# Rotation, sensitivity and ordinary faults

The [sky prediction](protocol.md) is frozen. This simulation supplements its sensitivity plan. The same 2016 recordings supply a small number of backgrounds. The random seeds perturb the timing and signs, never the underlying measurements. All operations act on complex integrations after averaging.

## Paired samples

Given p = (Q₁,U₁,V₁) and q = (Q₂,U₂,V₂) from simultaneous normalized voltages, store three terms

```text
A = Q₁ Q₂
B = U₁ U₂ + V₁ V₂
C = V₁ U₂ − U₁ V₂
```

Multiplying Y₁ by exp(iθ) gives a dot product of A + B cos θ + C sin θ. Store the mean of the three products per eight samples and, separately, the three products of the means. This suffices for arbitrary θ constant over each group. Store additional group results for gain changes and rapid common phase fluctuations. For every stretch keep 512 full complex samples per receptor per line to check these identities, including the independent formula using the inner product of electric fields. Offline checks must verify invariance under a common, randomly varying unitary matrix, including arbitrary rotations that mix receptors.

## Calibrations

Use 16 placements for each width 32, 64, 128 and 256 integrations. Pick the origin on the eight-integration grid and carry the exact counter through all three files. At ±30°, ±60° and ±90° apply either balanced random signs or signs of x ← 1 − 2x² from a cosine-distributed start, advancing through the gaps. Match placements across controls. For ±90° include alternating signs, blocks of two high and two low, and a quarter-cell slip at both later openings. Also multiply Y₁ amplitude alone by 0.7 or 1.3. Test a rapid *common* instrument phase fluctuation. Leave both bands alone for one state and invert both Y voltages on every other integration within each group for the other. The group mean can respond even if the instantaneous dot product is invariant. A common rotation that is constant within a group gives the exact unchanged baseline for either method.

A phase fault affecting only the first line at the receiver produces the exact same voltages as the first-line phase injection. It has the same scores by construction. The two-line geometry cannot distinguish these causes. A common phase switch applied to both frequencies cancels. Off-line comparison samples and the offset pointing remain unchanged during the targeted interventions. The new simulation never changes the sky thresholds.

For each method report the number of transfers before the surrogate screen and after all cuts, plus the number with the correct width and an origin error no larger than one eighth of a symbol. Omit surrogate work once the other thresholds preclude a pass. For the accepted random or chaotic phase cases with a correct clock, orient the estimate using A labels only and compare B and C full-cell signs with their known central symbols. A polarity error is scored even when every transition time was recovered. Treat low-amplitude non-detections as sensitivity limitations.
