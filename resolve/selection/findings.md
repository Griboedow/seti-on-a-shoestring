# Can choosing deep dips in total light bias the K2 wings?

**Yes. The size of the bias depends on how dips are chosen.** With missing counts only in column 550, selecting the deepest tenth of candidate placements raised the median early wing score from +0.030 to +0.589. Matching the recorded total depth of each event instead gave +0.055. HD 139139 itself gave **+1.220 early and +0.075 late**.

## What changes with selection?

Each [simulation](results.csv) used 4,096 schedules of 14 dips in one half of Campaign 15. A score of one corresponds to the published depths. For a loss on star A and a fault in column 550 we removed the same 0.88 times those depths from the total light. Both used identical selected times. Only A affected the [frozen wing photometer](../light/findings.md).

| Half and placement rule | Median total loss | Median wings, column fault | Median wings, A | Column trials ≥ observed wings | A trials ≤ observed wings |
|---|---:|---:|---:|---:|---:|
| Early, unrestricted | 0.881 | 0.030 | 0.898 | 4 | 3,224 |
| Early, depth matched | 0.875 | 0.055 | 0.922 | 1 | 3,262 |
| Early, deepest tenth | 1.127 | 0.589 | 1.456 | 125 | 1,223 |
| Late, unrestricted | 0.885 | 0.027 | 0.890 | 1,669 | 1 |
| Late, depth matched | 0.910 | 0.038 | 0.899 | 1,747 | 0 |
| Late, deepest tenth | 1.051 | 0.215 | 1.077 | 780 | 0 |

The actual total scores were **0.865 early and 0.937 late**. Selecting the deepest tenth overshoots both. Even **without any injection**, that selection raised the median wing score from 0.031 to 0.594 early and 0.028 to 0.211 late. Its median total scores reached only 0.247 and 0.171. Without injection, 25 of the 28 events had zero [depth matches](pools.csv), so we could not construct depth-matched schedules in either half.

The recorded early wing loss was unusually large in the depth-matched column simulations. The late wing loss fell below every depth-matched A simulation. These tails are conditional on two narrow models. The [separate comparison of halves](../transfer/findings.md) had poor sensitivity to a change. The present exercise cannot establish one.

## How we matched the dips

The [discovery team](https://arxiv.org/abs/1906.11268) found these events visually. We do not know their full selection function. The [plan](plan.md) moved each integrated box by whole exposures within the original half, keeping its center in the original eighth. We excluded the true events and two exposures on either side. Each eligible placement retained at least half the unmasked squared weight and 70–130% of the event's original projected weight.

We screened each placement **in isolation**, using only total light. Depth matching required a coefficient within 0.15 of that event's [measured joint coefficient](../epochs/events.csv). We then drew from each pool, rejecting overlaps and schedules outside 80–120% of the original pooled weight. We refitted the schedule using all its events together. The final total need not equal the original exactly.

The same quiet data recur across schedules. The wing estimator, projected trends, fixed injections and choice of halves all use the same campaign. These frequencies do not give independent false-alarm probabilities. A column fault accompanied by charge redistribution or an error in neighboring pixels could give a different result.

## Replay

Cache the [target file](../../five/irregular/fetch.py) as for the [wing study](../light/findings.md#reproduce). Run `python experiment.py` and `python verify.py` here with the [repository environment](../../requirements.txt). The [locations](locations.csv.gz) and [draws](trials.csv.gz) use zero-based cadence indices in the 4,308-exposure grid. The verifier reconstructs all 40,960 accepted schedules as time series and checks overlaps, projected weights, fitted totals and wing scores.

[Both targets](../README.md) · [All results](../../RESULTS.md)
