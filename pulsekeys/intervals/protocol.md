# Does the sign of a symbol predict the next interval?

## Rule fixed before opening the new profiles

A sender can put energy in one of two quiet windows after a pulsar pulse. A positive contrast means the earlier window is brighter. Predict the next symbol **two rotations after a positive sign and five after a negative sign**, or the same alphabet with signs exchanged. Each symbol is a fair independent sign. Waiting time is part of the code. The receiver knows neither the first event time nor the sign convention. There is still a clock in the model, one pulsar rotation. We do not assume equally spaced symbols.

[Pulse interval modulation](https://doi.org/10.1155/2010/658451) and [chaotic pulse-position modulation](https://arxiv.org/abs/nlin/0211019) have engineering precedents. [BLIPSS](https://arxiv.org/abs/2305.18527) sought periodic radio trains. Earlier repository studies predict a [gap from a gap](../../chaos/intervals/protocol.md), test [burst waiting times](../../chaos/burst_timing/protocol.md) or look for a [reference with fixed spacing](../reference/protocol.md). Here the signed intensity difference predicts the gap, including when individual events cannot be identified. Intrinsic variability, scattering, periodic interference and gain changes could also yield a dependence.

## Data

Use all [127 selected records](data/sample.csv) of 512 through 1,023 rotations in the [1284 MHz MeerKAT archive](https://doi.org/10.5281/zenodo.18980772) after excluding the two pilots and all 937 earlier campaign names. Keep the [previous source checks and window algorithm](../reference/data/README.md). Drop sources failing native quality or window geometry only. Use early minus late intensity. A physical control is the same two 32-bin windows with starts separated by 96 bins before the main pulse [a,b). Require both windows entirely inside the off mask and ending by a−16. Prefer the first start closest to a−192 with the smaller index breaking a tie. Missing this control does not remove a target.

Repeat separately on the previously used intensity windows of [191](../response/README.md), [77](../deep/response/README.md) and [657](../reference/README.md) other pulsars. These retrospective results are descriptive. No previous target can trigger the new experiment and there is no pooled significance.

## Receiver

Take successive groups of 32 rotations and drop the final incomplete group. Retain the middle 28 measurements per group. The resulting four-rotation gap between groups limits direct dependence. Subtract the median and divide by 1.4826 times the median absolute deviation of the 28 values, then clip to ±3. Map a zero scale to zeros.

Let F be log likelihood against independent Gaussian noise. A state r counts how many rotations remain until a symbol. For delays s and l, initialize states 0 through l−1 with mass 2/(s+l) for r < s and 1/(s+l) otherwise, the stationary residual waiting time. Positive states count down with unit weight. State zero emits a sign and resets to s−1 or l−1, weighted respectively by 0.5 exp(±Ax − A²/2). Sum over every path and terminal state before taking the logarithm. Use A = 1.5, which gave the most strict recoveries across nonzero amplitudes in the [synthetic comparison](search/design.json). Gaussian weights are a scoring model. The observed ranks below set the decision rule.

For each group take half the difference between F(x)−F(−x) and the same quantity in reverse time. This isolates an orientation of the sign-to-gap rule. Time reversal or exchanging the two intensities negates the score. A different directional effect can mimic this prediction. As a timing control repeat with delays 3 and 4, preserving the mean wait of 3.5. Both 2 and 5 are congruent modulo 3, so test a period-three nuisance in [noise simulations](controls/plan.md).

## Decisions

* Compute a two-sided exact Wilcoxon signed-rank p on group scores, discarding exact zeros and using midranks for ties. Enumerate the sign distribution of doubled ranks by dynamic programming. Use the inclusive smaller tail times two capped at one. Use the signed sum of ranks divided by their Euclidean norm as z, zero in the degenerate case. For retrospective observations longer than 31 groups, split the group sequence into 31 consecutive parts with lengths differing by at most one, longer parts first. Use the mean score per part. Preserve all complete groups.
* An individual pass requires p times the number of eligible new sources ≤ 0.025, both halves of the signed-rank sequence agreeing in direction with the total (split at floor and refit the ranks in each half), and larger absolute z than the 3/4 and available pre-pulse controls. Also report the strongest source without this filter.
* For the new population count p ≤ 0.01 before correction. Use the upper binomial tail with success probability 0.01 and require p ≤ 0.025. Report the same count in each control. Discrete p values can make this conservative. The two tests assume approximately independent symmetric group scores under the null and independent pulsars for the count. Shared artifacts and asymmetric noise can invalidate them. No statistical pass would identify a transmitter.

## Sensitivity

Apply the [separate recovery plan](recovery-plan.md) to continuous simulated messages on the measured backgrounds. Compare against identical event times with signs randomly permuted. Keep timing recovery, sign recovery and source detection separate. No candidate-dependent tuning.
