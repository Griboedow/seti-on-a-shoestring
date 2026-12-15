# Local protocol for bounded control of irregular waiting times

Written after examining catalogue schemas, session occupancies, timestamp precision, cross-file agreement and the published literature. No return score or validation phase has been evaluated. The training command will bind a local record to the code, plan and file digests. There is no external timestamp.

## Motivation and distinction

[Rulkov et al.](https://arxiv.org/abs/nlin/0211019) demonstrated chaotic pulse-position modulation. [Chen and Wornell](https://sia.mit.edu/wp-content/uploads/2015/04/2001-chen-wornell-jvlsi.pdf) describe embedding a symbol by quantizing a host value. The following combination is a receiver hypothesis. It has no established connection to magnetar engines.

An irregular source is ready to burst after an unpredictable waiting time. A hypothetical controller can withhold each burst briefly and release it with accurate timing, at low marginal cost compared with creating a whole new luminous pulse. Let `x = ln(gap in seconds)`, `u = f x` modulo one. Set the next phase to

`u(next) = 2 u(previous) + phase + bit/2` modulo one.

Delay until the first allowed gap for the desired bit. This increases the natural wait by less than `exp(1/f) − 1` in fractional terms. The phase map expands small input errors by two per step and wraps. Ideal payload perturbations drop out of the state after the next doubling. An observer needs two consecutive gaps to read a choice, with no absolute clock epoch, field phase or flux calibration. A constant change in time units or redshift shifts the fitted phase. Changing the rate of *uncontrolled* triggers need not change the rule. The controller still needs a stable relative timebase and fine control of release. This is a proposed signature of one chaotic timing scheme. Ordinary stochastic bursts can supply every unperturbed gap.

[FAST](https://arxiv.org/abs/2304.14665), [Nançay](https://arxiv.org/abs/2407.10155), [Green Bank](https://arxiv.org/abs/2410.10172) and [Effelsberg](https://arxiv.org/abs/2510.08367) studied the relevant bursts. [Temporal memory](https://arxiv.org/abs/2607.14421), [clustering-induced false periods](https://arxiv.org/abs/2611.25704), [aftershocks](https://doi.org/10.1093/mnras/stad2532) and a [protocol claim](https://github.com/SteamPunkPhysics/FRB-Transport-Protocol-Reanalysis) motivate explicit controls. A repository search located [a fixed tent law on stellar peak trains](../intervals/protocol.md) and [a fluence-rank rule and arrival clock on another repeater](../repeat_frb/protocol.md). Our distinct prediction is transfer of a **two-slot progression in the fine fractional part of log waiting time**, with a fixed expansion, scale and offset across activity epochs and telescopes.

## Samples fixed before scoring

- FRB 20220912A. Train on the first two FAST observing dates (MJD 59880, 59882), validate independently on all later FAST dates and on Nançay. Nançay is an independent instrument check and includes earlier dates. Use only its 68 FRB 20220912A log windows. Match the precise candidate filenames to each rounded supplement time by burst ID. Exclude an entire window if any discrepancy exceeds 0.433 s (half the supplement's 0.864 s tick plus a margin) or if any candidate times coincide. Use all logged windows as an audit.
- FRB 20240114A. Train on both Green Bank dates (MJD 60363 and 60370). Validate separately at Effelsberg on MJD 60439 and all subsequent Effelsberg dates. Exclude Effelsberg's five detections before Green Bank.
- Split each instrument at integer MJD boundaries and Nançay scan boundaries. Treat other dates as observing groups, with any gaps above 180 s breaking adjacency. Collapse chains of gaps below 0.1 s to their first event within each group. Use adjacent gap pairs where **both** lie in [1,180] s. Never reconnect across a rejected gap. Fewer than 40 eligible pairs in a validation sample makes the source inconclusive. Report how many survive. Check narrower, wider and zero merging separately on frozen choices. Check a stricter maximum gap. Do not equate catalogue span with live exposure.

## Estimator and decision

For a pair of successive gaps a,b define `z = f (ln b − k ln a)`, taking `k = 2`. Search f = 8 through 64 in increments of 1/64 cycles per natural log unit. Choose the largest modulus of the mean of `exp(4π i z)` on discovery pairs, breaking ties by lower f. Freeze phase = argument divided by 4π, modulo 1/2. For both validation sets keep **both** numbers unchanged. Also train k = 0 (logarithmic lattice, independent of preceding gap) and k = 1 (fixed ratio progression) as alternatives. All scores weight eligible pairs equally.

Let `r = z − phase`. Assign each pair to the nearer of slots 0 and 1/2 modulo one, using the sign of `cos(2π r)`. For each slot sum `cos(4π r)` over its assigned pairs and divide by the **total** pair count. Our score S is twice the smaller of these two numbers. Flat phases have expectation zero for each component. A single narrow peak cannot by itself fill both. The discovery maximum is selected and has no significance attached.

A source passes only when **both** validation sets each have at least 40 pairs, S ≥ 0.12, at least eight assignments to each slot and S strictly larger than each frozen alternative and the same k = 2 rule applied backwards at the same f and phase. Require in each set two one-sided control tails ≤ 0.005 (0.01 divided over two sources). Tails count ties, adding one to numerator and denominator for 999 replicates. The paired requirements are intersections, with no multiplication of tail probabilities. Report each set even when discovery looks poor.

1. Shuffle valid gaps among their valid positions within consecutive blocks of 12 gaps per group, restarting at gaps above 180 s. Short invalid gaps stay in place. This preserves the local distribution, sum, selection mask and clock lattice in each block.
2. Hold all integer parts of `f ln(gap)` fixed, redraw only their fractional parts uniformly, and score the same positions. This preserves coarse order, slow changes and clustering up to one log cell. The eligibility mask stays fixed even for edge cells. Neither conditional ensemble is an exact physical model.

## Sensitivity

Simulate full reselection from observed waiting times interpreted as readiness intervals. Preserve activity breaks and observation spans. Use a hidden phase and an on-grid or off-grid f, independent fair bits, native rounding, independent timing jitter and lost pulses. Report transfer, recovery of the injected scale, retained usable pairs and score, including weak coverage. Challenge with a conventional quantized clock, a memoryless log lattice and unmodified stochastic or permuted gaps. Calibrate actual injected decisions against the same validation controls. This tests the receiver on observed cadences and assumes detected events are representative of readiness opportunities. It cannot measure the true missing fraction or the energetic cost of delaying a burst.
