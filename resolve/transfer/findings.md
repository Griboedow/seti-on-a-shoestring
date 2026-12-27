# Did the early wing deficit recur on other K2 stars?

**HD 139139 gave +1.220 of the published depth in the first half. The median of 22 other bright stars on the same output was +0.147.** Seventeen had the same sign, but their median ranked only 241st among 1,909 placements. A large shared error is unlikely under the tested model. A smaller effect could escape this check.

![Comparison-star median and HD 139139 wing scores at the actual times and under matched shifts](transfer.png)

Bars mark the 1st to 99th percentiles of shifted scores. Ticks show medians. We injected a proportional wing loss on the comparison stars and the modeled A loss on HD 139139. The last row shows the **absolute** difference, with the same loss model in both halves.

## Same stars, different pixels

[Earlier comparisons](../neighbors/findings.md) tested raw counts on the readout channel. This [follow-up](plan.md) asks whether the [wing photometer](../light/findings.md) itself gives a common response. At the exact K2 cadence IDs, we hid each star's brightest column and summed the next column to the right. We learned the relation between wing shape and log wing flux in eight held-out blocks, excluding the actual events, their buffers and the block under test with a one-day margin. The fitted weights stayed fixed during injections.

The original full-sequence shifts could move the strongest events between halves. The median retained template energy relative to the actual placement was 117% early and 73% late. Here each half keeps its own 14 events. We rotated the two halves together by 1 through 2,153 exposures. We omitted the actual events and buffers from every shifted fit, requiring **80–120%** of each star's observed squared template weight after removing time and pointing terms. A comparison median needed at least half the stars. A paired difference needed qualifying measurements in both halves.

| [Comparison](controls.csv) | Positive | Median | Upper rank fraction | Recovery at 0.88 | Recovery at 0.44 |
|---|---:|---:|---:|---:|---:|
| All, early | 17/22 | +0.147 | 12.6% | 99.7% | 57.4% |
| Flat cores, early | 10/14 | +0.156 | 17.1% | 96.7% | 35.5% |
| All, late | 11/22 | +0.008 | 43.7% | 100% | 98.7% |
| All, early minus late | 17/22 | +0.146 | 18.1% | 97.5% | 31.8% |

Recovery required a positive majority and a median in the upper 1%. A scale of 0.88 removes 88% of each listed depth from the surviving light. For a difference we injected only in the early half. The early ensemble flagged 18/1,908 unchanged placements and zero reversed ones. Its observed median was below the 5th percentile of full injections (+0.655). Dropping any one star left +0.111 to +0.182. [No individual comparison star](stars.csv) reached the early 1% criterion. Stars share spacecraft motion, so their signs need not be independent.

## Does the loss change halfway through?

The [target scores](target.csv) reproduce the earlier result. The early +1.220 exceeded all 1,623 unchanged shifts. The late +0.075 was below all 1,605 simulated A losses. The target's own A recovery at the 99th percentile was 49.9% early and 92.3% late.

The paired test is weaker. With a loss on A throughout, **57 of 1,194** matched shifts gave an absolute difference at least as large as the observed 1.145. The 99th percentile was 1.878. Only 1.4% of early-only and 4.4% of late-only trials crossed it. A broader ≥60% energy requirement gave a similar threshold of 1.856. We cannot establish a change of source or mechanism.

This is a retrospective check of a split already seen in the data. The shifts overlap, their masks and star counts vary, and they do not replay how the events were discovered. Both a local detector fault and a weak common effect remain possible. All measurements use the same spacecraft.

## Replay

Run `python analyze.py`, `python verify.py` and `python plot.py` here with the [repository environment](../../requirements.txt) for the archived [measurements](samples.csv.gz). The archive includes every placement. Zero-energy rows have zero placeholders and are excluded by both cuts.

For a pixel rebuild, run `python fetch.py` in [neighbors](../neighbors/files.csv), then `python measure.py`, `python analyze.py`, `python verify.py --raw` and `python plot.py` here. The target A trials use the [frozen injection ingredients](../light/cadences.csv). Verification refits all 23 stamps by singular value decomposition with the original pivoted rank cutoff. It checks every eligible score and injection, the individual ranks, ensemble thresholds and paired test.

[Both targets](../README.md) · [All results](../../RESULTS.md)
