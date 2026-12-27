# Which HD 139139 dips drive the wing contrast?

**No single dip or pair explains the difference.** The measured early-minus-late wing response was 1.145 times the published dip scale. After excluding the most influential pair, events 9 and 21, the difference was still 0.662. A cut on unusual pointing left it at 1.132. This is a sensitivity check on a known contrast. The [earlier timing test](../light/stability_plan.md) did not establish a change at the 99% level.

![All 28 published K2 dips, showing the total-image and wing estimates alongside the pooled wing coefficient in each half](events.png)

## Where the difference comes from

The [frozen wing estimator](../light/plan.md) uses K2 pixels outside saturated column 550. We kept its predictions and the exact 3,790 exposure times. On the same exposures we measured negative log flux for all recorded pixels. We removed the same time and pointing terms in each of the eight blocks, then fitted the [28 integrated boxes](../../smear/events.csv) jointly. A positive scale means lost light. A scale of one means a loss equal to the published depth, to first order.

| Estimate | Early, 14 events | Late, 14 events |
|---|---:|---:|
| Pooled full image | 0.865 | 0.937 |
| Pooled wings | 1.220 | 0.075 |
| Predicted wing response for losses on star A | 0.867 | 0.862 |
| Equal-event mean in wings | 1.450 | 0.104 |
| Equal-event median in wings | 1.270 | 0.296 |
| Wings, durations ≤2 h | 1.406 | 0.486 |
| Wings, longer durations | 1.183 | 0.028 |
| Wings, depths ≤220 ppm | 0.819 | 0.091 |
| Wings, deeper events | 1.371 | 0.056 |

The [groups](groups.csv) were fixed in the [plan](plan.md). The duration and depth splits preserve the direction of the contrast. Weak events have noisy individual scales. For example, event 2 has a large wing estimate of 3.51 but just 1.6% of the early weight. [Event 9](events.csv) has 10.8% of the weight and the greatest influence on the early result.

## Can one bad measurement do this?

* [One- and two-event exclusions](deletions.csv) allowed each excluded dip its own independent coefficient. The early wing scale fell as low as 0.961 without event 9 and 0.860 without events 4 and 9. The smallest early-minus-late difference was 0.886 for a single deletion and 0.662 for a pair. Neither fell by half or reversed sign.
* [Removing one exposure](cadences.csv) and refitting the time and pointing terms left early scores of 1.143–1.274 and late scores of 0.024–0.237. There were 74 and 107 distinct in-event exposures.
* We removed positions unusually far from the nearest quiet training measurement, using the quiet 95th percentile of each held-out block in standardized pointing coordinates. Of 186 exclusions, only one was inside a dip, event 22. The [remaining data](coverage.csv) retained 99.0% and 98.3% of the projected template energy. The wing estimates were 1.241 and 0.109. Excluding any two events as well left a minimum contrast of 0.646.

These tests measure leverage. They leave the physical cause unresolved. The full image helped select the events, both estimates use the same spacecraft, and a shared seasonal error could affect many dips. The expected A response evaluates the fixed injection model at the actual times. It does not measure how often noise hides a real dip. We did not refit the wing training model or assign independent significance to the most influential deletions.

## Reproduction

Use the [K2 files](../../five/irregular/fetch.py) and saved [wing series](../light/cadences.csv). Run `python influence.py`, `python verify.py` and `python plot.py` here. The checks explicitly project the nuisance terms, solve each omitted-event regression, audit pointing by brute force and verify single-exposure omissions using the regression deletion identity. Dependencies are NumPy, pandas, SciPy, Astropy, requests and Matplotlib.

[Both targets](../README.md) · [All results](../../RESULTS.md)
