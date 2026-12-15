# One bounded state change with unknown phase and drift

The [benchmark](protocol.md) fixes the control budget and comparisons. All angles below are in radians modulo 2π unless a real lift is specified. We allow any initial state and affine receiver phase. In a worst-case statement the receiver must work for all of them. In a probabilistic statement we use either minimax success over those unknowns or independent uniform offset, slope and initial state on the circle. An external estimate of any of them changes the comparison.

## What is paid for

There are four equally spaced reads and three state transitions. After read p, with p in {0, 1, 2}, the transmitter may apply one input d with |d| ≤ δ. For the main binary code p = 1 and d = sδ with s = ±1. The input is upstream of the phase operation. The receiver knows the two possible codewords. Neither end adapts the kick to the unknown state or noise. The initial state can be whatever the preceding operation left behind.

```
x[j+1] = G (x[j] + d 1{j=p}) + c + ν[j]
y[j]   = x[j] + α + jβ + ε[j]                  j = 0,1,2,3
```

G is a nonzero integer so phase wrapping is well defined. A passive rotation has G = 1. Two ideal doublings per interval give G = 4. A phase conjugator has G = −1. The constant drive c is unknown. The ν terms are net state disturbances after each operation. The ε terms are readout errors. We compare equal allowed state displacements, number of reads and elapsed intervals. Maintaining these operations can cost very different amounts of power, bandwidth and phase stability.

## A maximal observable in four reads

Write E for the forward shift. Apply (E−1)²(E−G) to the observed phase and keep its single output R. All coefficients are integers, so this is valid directly on wrapped readings.

```
w = (−G, 2G+1, −G−2, 1)
R = w·y = G d a[p] + ν[0] − 2ν[1] + ν[2] + w·ε
a = (1, −2, 1)
```

Indeed, y[j+1]−G y[j] contains the scaled input, ν[j], readout errors and an affine sequence including c. Two differences eliminate that sequence. For G ≠ 1 the three nuisance directions are 1, j, Gʲ. Given two records with the same R, fit those three real coefficients to the first three differences between their respective readings, choosing any angle lifts. The coefficient matrix is invertible. The fourth reading then agrees modulo 2π since w ends in 1. Thus equal R is equivalent to differing only by a nuisance shift. **No invariant information is lost.** With only three reads all records are equivalent. This argument assumes free unknown initial phase, offset and slope.

Uniform shifts on this nuisance group remove any remaining label information along an orbit. An invariant decision has the same success at every shift, and every receiver's worst-case success is at most its uniform-shift average. A Bayes-optimal invariant rule therefore also attains the minimax value. This does not impose a new random phase on every sample. Reusing an unknown across many packets gives a different receiver more information.

For the centered code put T = −sign(G) R and m = 2|G|δ. Its two ideal values are ±m. Their half separation on the circle is dist(m, πℤ). A tie of both labels occurs whenever m is a multiple of π, even at zero noise. For 0 < m < π choose the sign of sin T. Reverse this orientation if sin m is negative. At δ = π/32 the centered G = 16 code aliases. An edge kick can have a different alias, so this is a failure of a specified code. Unknown gain, read order or the sign convention can introduce further ambiguities.

## Sharp bounded-error comparison

Let |ε[j]| ≤ b and |ν[j]| ≤ a independently in the adversarial sense, with every point of the error box allowed. The centered G ≠ 1 code guarantees a correct decision for every nuisance and error exactly when

```
||w||₁ b + 4a < dist(2|G|δ, πℤ).
```

The real error interval reaches both endpoints and contains everything between them. Once the two arcs intersect, equal R gives an actual ambiguity by the orbit argument. For positive G the norm is 4(G+1). The centered G = 4 code tolerates b < 2δ/5 at a = 0 and δ ≤ π/16. Conjugation tolerates b < δ/2 in that range.

For G = 1 the nuisance directions reduce to 1 and j. A unit kick leaves one of the vectors

```
s₀ = (0,1,1,1),   s₁ = (0,0,1,1),   s₂ = (0,0,0,1).
```

These are within 1/3, 1/4 and 1/3 in maximum norm of the affine sequences (1+j)/3, −1/4+j/2 and (j−1)/3 respectively. Subtract the corresponding scaled line using the unknown phase and drift. Each possible codeword is then within δ/3 of the same zero record. At b ≥ δ/3 any two allowed codewords can therefore give identical data, even if the two signs use different timings. Conversely (−2,3,0,−1) annihilates both nuisance directions and gives an edge signal of 2δ with noise at most 6b. For δ ≤ π/16 this proves the sharp passive threshold b < δ/3. With fixed middle timing the threshold is δ/4, attained by w at G = 1. These passive thresholds assume a = 0.

Thus 0.36δ of readout uncertainty separates G = 4 from every passive one-kick code. The comparison includes a regular phase-conjugating counterexample which tolerates even more uncertainty.

## Independent Gaussian disturbances

Take independent real Gaussian ε of variance σ² and independent real Gaussian ν of variance v, then wrap. For a centered kick the variance of the lifted residual is

```
s² = (6G² + 8G + 6) σ² + 6v.
```

For m reduced to [0,π] by taking the absolute principal angle, the correct-decision probability of the oriented sine rule is the sum over all integers l of

```
Φ(((2l+1)π − m)/s) − Φ((2lπ − m)/s).
```

Here Φ is the standard normal CDF. This is optimal for G ≠ 1 with the given centered code. The wrapped normal density at t is proportional to the product over r ≥ 1 of 1 + 2q^(2r−1) cos(t) + q^(4r−2), with q = exp(−s²/2), by the [Jacobi product](https://dlmf.nist.gov/20.5.E3). Each factor decreases from 0 to π in angular distance. Hence the nearer of the two phases has larger likelihood. For G = 1 this rule is achievable but one more invariant is available.

The [numerical checker](verify.py) independently integrates the sine decision by the odd-harmonic series

```
1/2 + (2/π) Σ_{k positive odd} sin(km) exp(−k²s²/2) / k.
```

### A ceiling for every passive timing and receiver

Let D contain rows (1,−2,1,0) and (0,1,−2,1). At G = 1 the two second differences are a maximal invariant. For the upper bound allow the receiver both **unwrapped** differences. Wrapping can only discard information. More explicitly, given the unwrapped differences, reconstruct a four-vector with those differences and add an independent uniform offset and slope before wrapping. This simulates the uniform-nuisance observation exactly, since the omitted component was affine. The uniform average also bounds worst-case success.

The possible shifts of the differences per unit input are (−1,0), (1,−1), (0,1). Their common Gaussian covariance is

```
Σ = [[A, −B], [−B, A]],   A = 6σ² + 2v,   B = 4σ² + v.
```

For equal prior probabilities two Gaussian means with common covariance give success Φ(d/2), where d is their Euclidean distance after whitening. This follows by projection on their connecting line. Whitened squared lengths of the edge and middle vectors are respectively A/(A²−B²) and 2/(A+B). The edge wins whenever σ > 0 since 2B−A = 2σ². The triangle inequality bounds the distance of **any two** allowed shifts by twice δ times the largest length. Opposite maximum kicks on the same edge attain it in this relaxed experiment.

The passive ceiling is therefore Φ(δ sqrt(A/(A²−B²))). To approach it, use an edge kick, take each wrapped second difference in [−π,π), and apply the whitened linear discriminant. It agrees with the unwrapped rule unless one of the two differences crossed a branch cut. The probability of that event is bounded by

```
Q((π−δ)/sqrt(A)) + Q((π+δ)/sqrt(A)) + 2Q(π/sqrt(A)),    Q = 1−Φ.
```

This gives an achievable lower bound. The [table](benchmark.csv) retains the penalty explicitly when the two printed endpoints round to the same value. At v = 0 the centered and best passive ceilings simplify to Φ(δ/(σ sqrt(5))) and Φ(sqrt(3/10) δ/σ). A convenient first-edge integer contrast for that noise law is (−3,4,1,−2). Its own sine decision can wrap sooner than the two-coordinate rule.

### Where noise enters

For SD τ added after each observed update, v = τ². Before the operation, v = G²τ². For two successive multipliers g₁,g₂ with independent SD τ disturbances after each, v = (1+g₂²)τ². These choices must not be interchanged. A kick inserted **after** the gain also loses its gain factor in R. Under correlated errors the residual variance instead uses the full covariance of (ε,ν) with coefficients (w,1,−2,1). The passive whitening and ceiling must then be recomputed.

The benchmark compares open-loop displacement budgets. A passive source allowed an additional powered actuator, repeated inputs, a phase reference from neighboring packets, or a more precise clock is a different comparator. In particular a conventional gain stage providing Gδ at the input of a rotation would avoid the expanding source's extra readout-noise factor.
