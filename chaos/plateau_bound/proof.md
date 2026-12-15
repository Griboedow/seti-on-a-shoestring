# An upper bound with a finite observation horizon

## What is compared

Take the [train model](../plateau_link/protocol.md). The doubler evolves by
`x[j+1] = −2(x[j] + d[j]) + c` on the circle. The receiver observes
`x[j] + a + bj + ε[j]` modulo 2π at ticks 4k + {0, 1, 3}, for 0 ≤ k < N.
The last observed tick is J = 4N−1. All updates occur, including the erased
tick. The independent real Gaussian errors have σ = π/64. Each independent
fair sign generates one input of ±δ, δ = π/32, just after its scheduled
tick and before the update. Timing is known for each possible label.
Changing that label cannot change any other packet's input.

The initial phase, a and b are independent continuous uniform angles,
independent of the labels and errors. The drive c can be fixed or independently
drawn. The comparison charges every sign and allows offline decoding.
No receiver gets any other data. The [passive fit](../plateau_link/proof.md)
uses its original slot 0, slope estimate and endpoint treatment throughout.

## Constructing a second history

For a command at tick t, let z = −1/2 and define a vector over observed j

    h_t(j) = z^(t−j) for j ≤ t, zero otherwise.

Start with a positive history. In the negative history shift the initial
state by 2δ z^t and flip just this command. The noise-free difference
(negative minus positive) is 2δ h_t modulo 2π. At t the two states differ
by 2δ immediately before opposite kicks. Their next states coincide.
If the positive and negative commands use different ticks u and v within
the packet, superposition gives the same construction with
g = (h_u + h_v)/2 and initial shift δ(z^u + z^v).

On the finite grid set X = [1, j, h_J]. Choose any least-squares fit
Xβ to g. In addition to the initial shift above, translate the negative
history by

    Δa = −2δ β₁,   Δb = −2δ β₂,   Δx[0] = −2δ β₃ z^J.

All three translations preserve the joint prior. The last translation
contributes −2δ β₃ z^(J−j) at tick j. Thus the mean difference has a real
lift 2δ(g−Xβ). The integer tick grid and integer gain allow all translations
to be reduced on the circle. For N = 1 the third column is affine on
{0, 1, 3}, so only the first two are needed.

Give an oracle the positive representative of the resulting pair and all
other labels. Either member still has conditional probability 1/2 because
the transformation is a prior-preserving bijection. Give it independently
noisy real observations with the means lifted as above. Wrapping recovers
the original experiment. Projection onto the line joining those Gaussian
means gives an upper bound on the original correct-decision probability

    Φ((δ/σ) ||P g||),    P = orthogonal projection off col(X).

The construction bounds each bit separately. It need not use the same
pairing for different bits. Averaging the ceilings bounds mean bit accuracy.
It does not give the probability that a whole train decodes without error.
Alternative integer lifts could strengthen the bound.

## How much timing freedom matters

For sign-dependent times, ||P g|| ≤ max(||P h_u||, ||P h_v||). For each
position that maximum is already available in the bound for a common time
for both signs. The ceiling for arbitrary predetermined schedules takes the
maximum **before** averaging across positions. A single fixed slot for
the whole train maximizes **after** averaging. These operations need not agree.

The first strict separations for fixed slots 0, 1, 2 and 3 are respectively
34, 44, 2 and 1 packets. Slot 3 of the last packet cannot affect any read.
Slot 1 wins among common slots at every tested length 1 through 48.
The last slot-1 command lies close to the terminal direction h_J.
Removing this nuisance can penalize it more than slot 0. Only the last
packet favors slot 0, starting at N = 10 over this grid. At N = 44 the
common-slot margin lies in (2.2238236, 2.2238237) × 10⁻⁶. The variable
schedule margin is negative there and lies in (7.1749593, 7.1749594) × 10⁻⁵
at N = 45. Removing only [1,j] crosses at 45 for slot 1.

## Why future readings change the answer

The fitted translations usually leave a clock difference or terminal
state difference visible outside the record. Discard them for a comparison
allowing arbitrary future reads. The original cancelling shift then gives
an identical future, with no translation of a or b. Summing the squared
backwards weights for slots 0 through 3 gives at most

    (1+1/4+1/64, 1+1/4+1/16, 1/4+1/16+1/64, 1+1/16+1/64)
        / (1−1/256) = (324, 336, 84, 276)/255.

The largest value is 112/85. The same triangle inequality covers timing
selected by the current sign. Thus the [earlier 48-packet certificate](../plateau_link/proof.md)
extends to this timing class with just the continuous uniform initial phase
prior, also if the clock parameters are revealed. This argument assumes
future commands cannot re-encode the sign. Earlier side information about
the actual initial state, a discrete seed list, feedback or cross-packet
encoding can break the pairing.

For any N ≥ 48 one can partition the passive observations into blocks
of 48, merging any remainder with the last block. The passive guarantee
beats the future ceiling at every length 48 through 95. Each block can
start at any phase and use its own fitted intercept and slope. This uses
all endpoints without a transmitter reset. The weighted average therefore
retains the separation for arbitrarily long trains with a stable clock.
This extension uses a blocked receiver, without extrapolating a linear
union bound on unwrapping errors to infinite length.

## Numerical checks

[bounds.py](bounds.py) computes rational sums, centered time moments and
squared norms of h_t recursively. The overlap with h_J is z^(J−t)||h_t||².
After removing the constant and slope, remove the remaining terminal
direction only if its squared norm is positive. For Φ(√q), q ≤ 6, integrate
the alternating series of exp(−x²/2) through orders 39 and 40. Term ratios
are at most q/6. Round each recurrence outwards in units of 10⁻²⁰.
[verify.py](verify.py) checks the normalization using Machin's formula,
the passive unwrap charge of 10⁻¹⁴ using the Gaussian tail inequality,
and each separation via disjoint intervals. The charge is deliberately
conservative and fixed for all lengths here. The JSON endpoints are
integers to be divided by the recorded scale.

Independent checks use exact forward dynamics in turns, a dense matrix
pseudoinverse with its numerical rank checked, and all 16 ordered timing
pairs per position. The one-packet projected squared norms are exactly
(2/7, 8/7, 2/7, 0). The [protocol](protocol.md) distinguishes the
exploratory slot-1 calculation from the subsequent schedule check.
