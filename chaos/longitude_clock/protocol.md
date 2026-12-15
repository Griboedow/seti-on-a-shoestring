# A fixed clock in the longitude of PSR J0953+0755

## Question and known results

The [earlier two-channel search](../repeat_sky/protocol.md) used the sign
of the pulse peak longitude in two Parkes frequency sums. None of its
twelve ±16-bin, 50-rotation replays passed. The best single lag in A was
100 for ten of them. The sky choice was 30 and did not transfer. The
[order test](../parkes_count/longitude.md) asked about eight-slot ranks.
The [laser experiment](../repeat_link/README.md) supplies a reason to look
for repeated words. [Morello et al.](https://arxiv.org/abs/2004.03701)
discuss sensitivity of folding periodic signals. We search a different
coordinate, using every pair of rotations at the same word position. This
is a follow-up on known data. It cannot provide a new observation.

**Prediction before calculating these scores.** Pooling multiples of a
candidate period in continuous longitude should distinguish the shortest
repeat from its double and recover at least ten of the twelve known strong
replays. If the measured sky itself carries such a repeat, the period
selected in A should persist in B and C and its folded profile should
match A up to a common shift in the two bands.

## Measurements

Use the [Parkes powers](../parkes_count/README.md) behind
[Dawson et al.](https://arxiv.org/abs/2201.05763v1). Reproduce the first
3,900 full gates, the original 97-bin template, ±80-bin search, row
correction and +500-bin control from the earlier search. Take the earliest
maximum on ties. Use A, B and C of 1,300 consecutive rotations each,
without dropping any pulse. One bin is 64 µs. The two interleaved frequency
sums share the source and electronics. This is spin longitude in total
power. There is no electric-field phase.

In each stretch and frequency sum subtract the median. Clip at ±2 times
1.4826 times median absolute deviation, with minimum clipping limit one
bin. Subtract the resulting mean and normalize to unit RMS. Assign zeros
if constant. Do not rank, binarize, excise weak pulses, or wrap the record.

## Period and template

For every integer p in 16–128 sum z(i)z(j) for all i < j with j−i a
multiple of p. Equivalently, sum the squared phase-bin totals of the
folded series, subtract the total sum of squares and halve. Divide by the
square root of the exact pair count M. Record the smaller of the two band
scores. A period with the same average per-pair repeat as its double
benefits from more pairs. Shared terms and serial dependence preclude
interpreting this as a Gaussian z-score.

Choose the maximum joint score in A, earliest period within 1e−10. For B
and C test only this period. At that period require a plus-one upper rank
≤0.01 in each stretch, including ties to 1e−10. In A compare to the full
113-period maximum. In B and C compare to the fixed-period statistic.
Also require the sum of the joint B and C scores at the selected period
to exceed the sum at **each** distinct integer divisor and multiple in
the grid by more than 1e−10. This is a veto, never a chance to change
period. Record the two later unconstrained best periods for diagnosis.
Veto a repeat when the +32 ms control is also significant at this fixed
period in at least two stretches. Use 999 joint permutations of eight-
rotation blocks, including the final four as a block. As in the original
test, PCG64 seeds are [32631, 0, j] with j = 0, 1, 2. Carry both bands
together. Reuse this bank for injections. Permutation ranks are conditional
on block exchangeability.

A **second** requirement for a shared shape is a match of the A profile to
both B and C. Fold each band to phase-bin means at the selected period,
remove the across-phase mean and divide by Euclidean norm (zero if flat).
For each later stretch maximize the smaller band dot product with A over
all cyclic shifts of the folded profile, using one shift for both bands.
Require a plus-one upper rank ≤0.01 for each match against the same
permutations of that stretch, remaximizing the shift every time, with A
unchanged. This is a stricter tier after period detection. The offset is
unknown per stretch. No bit decoding or absolute clock continuity follows.

On the original sky alone repeat the full test twice for diagnosis.
First omit the recorder-row correction in both windows (a constant local
subtraction cannot affect the peak). Second use the original rows and
shuffle adjacent 10-rotation blocks separately inside each run of 130,
with 999 permutations from PCG64 [47281, j]. These are robustness
checks. They cannot rescue a primary failure. Long drifts, profile
variation and weak-pulse fitting can violate either null.
[Bilous et al.](https://arxiv.org/abs/2109.08500) describe natural
variability and scintillation. [Wang et al.](https://arxiv.org/abs/2204.09207)
report emission through the spin cycle, so even the displaced gate can
contain sky emission. The recorder can [couple the windows](../parkes_count/baseline.md).

## Recovery study

Run the whole search on each perturbation, retaining unaltered displaced
controls. Use twelve trials numbered 0–11 per condition. A word consists
of independent fair ±1 signs, shared across bands. Choose independent
uniform cyclic starts per stretch. Use NumPy PCG64 in the orders below.

1. Repeat the previous draws exactly with seed [31561, 0, trial]. Draw a
   50-sign word, three starting phases, then fresh independent signs for
   each of the 3,900 rotations. Add the repeated word at ±4 and ±16 bins
   **after** peak fitting. Also add the independent signs at ±16 bins.
2. Repeat those three trials by translating each 385-sample measured
   window **before** peak fitting. Evaluate the original template response
   at each trial lag minus the translation. No padding or circular shift
   is needed. This translates noise with the pulse, retains the same clock
   and template, and allows a different peak to win at the search limits.
3. At ±16 bins after fitting, draw fresh positive replays with periods
   25, 37, 50, 73, 100 and 127 from [47731, period, trial], word then
   starts. Give results for each period separately. No period gets a
   special score or threshold.
4. At ±16 bins after fitting, use independent words per stretch at
   periods (47,50,53) from [48235, 0, trial] and (50,50,50) from
   [48235, 1, trial]. Draw a word then its starting phase for each
   stretch in turn. The first is a changing-clock control. The second
   should preserve a period but should fail the shared-shape test.

Call the clock useful for a given replay setting at ≥10/12 exact period
passes and ≤1/12 passes at **any** period in its matching independent-sign
control and the changing-clock control. For shared shape additionally
require ≥10/12 exact shared-shape recoveries and ≤1/12 shared-shape
passes on unrelated 50-sign words. Treat the two injection stages
separately. Changing-clock and unrelated-word checks use fitted-coordinate
injections. Count replays as conditional sensitivity on reused data. A
regular source, sampling artifact or stable profile change could pass
these tests. No result alone identifies an intentional message or chaos.
