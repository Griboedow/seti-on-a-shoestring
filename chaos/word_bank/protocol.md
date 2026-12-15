# Which fifth signs actually protect four readings?

The [first correction](../word_channel/parity.md) used the product of four message signs as an unobserved fifth sign. It removed a first-slot ambiguity, yet its measured advantage [did not transfer fully](../isolated_peaks/README.md). [Chen & Wornell](https://dsp-group.mit.edu/wp-content/uploads/2024/11/Analogerrorcorrecting.pdf) describe the connection between tent-map initialization and digital encoding. Here we enumerate the full finite family, characterize its geometry and test the robustness of a selection rule across two sources. All four backgrounds have already been examined under the original parity law. The enumeration is new. This is a retrospective engineering comparison.

## Family and predictions before enumeration

Take every one of the 16 possible four-bit words j in the [same ordering](../word_channel/channel.py). A 16-bit integer M specifies the fifth sign for each word. Bit j of M is one for a positive sign. Use the center of the inverse interval in u, retain the first four angles only, and use the same amplitude A = 12°. The parity rule is the unique M whose sign equals the product of the first four.

Deleting the first measurement leaves a collision if and only if two words j and j+8 with identical last three bits choose the same fifth sign. Other single losses leave the first measurement intact. Therefore exactly 256 of 65,536 assignments should have no exact collision after any single erasure, with the upper byte the complement of the lower byte. Only these 256 will be compared as protected encoders. They give a uniform distribution over the sixteen four-sign suffixes, so the mean square emitted angle is A²/2 **at each position**. Other assignments are a diagnostic of ambiguity, with no equal-angle-budget assertion.

For every assignment compute its worst single-erasure distance over all pairs of distinct messages. For the protected subset, ask whether the parity assignment maximizes the worst distance. Ties within 10⁻⁹ degrees count as equal. Report the count of maximizers. Check whether a stronger ranking remains after resolving the count of nearest pairs. No physical energy estimate is made.

## Data comparison

Use the 21 and 13 complete blocks from [FRB 20220912A](../source_phase/README.md) and 26 and 26 from [Vela](../isolated_peaks/README.md), with exactly their own individual intensity-based fractions. Keep the same four-slot phase templates, perfect knowledge of fractions, uniform distribution over messages, squared wrapped angle error and equal weight among ties within 10⁻⁹ square degrees. Preserve each block's observed angles. No fitting of offsets. Report whole-word recovery with all readings, and averaged over each of the four possible known erasure positions. Exhaustive code scores are descriptive. A maximum chosen on a background has selection bias.

Select one protected encoder by maximizing the **smaller** of the two one-erasure word scores on the FRB bursts, breaking ties by maximizing the smaller of the two intact scores, then the smallest integer M. Test whether this choice exceeds the fixed parity rule by at least five percentage points on **each** Vela interval with one loss while losing no more than five points with intact words. Do not select or refit on the Vela data. This uses one file sequence from one observing run for the second object. Report the per-background oracle, the rank of parity and the selected rule alongside the digital cyclic comparison from the earlier studies.

## Execution

Use exact integer weights 720720/k for a k-way tie, including the transmitted word. Precompute the cost comparisons in double precision. A GPU can then evaluate every assignment using bit masks and population counts, without differences in floating-point summation. Audit against an independent CPU calculation and the earlier parity tables. The numerical result must reproduce offline without a GPU. Timing measurements compare these implementations on this machine. They are not a general hardware benchmark.
