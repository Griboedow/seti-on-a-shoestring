# Does HD 139139 dim outside the saturated column?

**An early deficit appears outside column 550. The late data show little of it.** A detector fault confined to that column would leave these pixels untouched. The full-campaign result is sensitive to how we sample the control times. The data cannot establish that the source changed halfway through the campaign.

![Shifted scores for constant and dimmed star A, with the observed early, late and combined wing loss, and the two-dimensional control distribution](wings.png)

## What the camera recorded

We measured only the outer light of the image, called the wings here. For HD 139139 we never used counts from column 550 to select, train or measure this light curve. The [earlier reconstruction](../../halo/findings.md) learned a ratio to the full stamp. This [new test](plan.md) learns how the shape of the remaining light predicts changes in its own sum. We train on quiet exposures while withholding one eighth of the campaign at a time and a further day on either side. Each normalized pixel fraction has a weight that changes with pointing and time. Summing column 551 first limits sensitivity to charge spreading there.

The measurement is the predicted log wing flux minus the observed value, with slow and pointing terms removed. A positive scale of one means the fitted loss equals the [published depths](../../smear/events.csv). We retained 3,790 exposures covering all 28 events. The simulations remove 0.88 times the listed losses, from the [previous full-image fit](../../five/irregular/findings.md). Only these source-specific injections need total light and the [estimated position of B](../position/findings.md).

## A result close to the cutoff

In the [first 509 comparisons](shifts.csv), the observed **+0.49494** just cleared the interpolated 99th percentile of **+0.49287**. Both halves were positive. Five control scores were as high, giving an inclusive rank of 6/510. The scale lies inside the simulated A range. This is a borderline pass under the planned percentile rule. Different weight regularization or row sums [change that verdict](scores.csv), and an [approximate raw-count reduction](raw.csv) gives +0.472 versus a +0.499 cutoff. Letting each event have an independent depth in turn leaves [remaining estimates](omissions.csv) from +0.376 to +0.654.

We [then extended the comparison](stability_plan.md) to all 4,307 nonzero circular shifts. Each row below requires at least 60% of the corresponding observed projected signal energy. The controls omit the real events and their two-cadence buffers. Early and late are the first and last four held-out blocks.

| Interval | Observed | At least as high without injection | 99th percentile | Recovery of A | Injected A range, 1st–99th percentiles |
|---|---:|---:|---:|---:|---:|
| Early | +1.220 | 0/4,295 | +0.864 | 55% | −0.480 to +1.728 |
| Late | +0.075 | 1,036/2,787 | +0.633 | 84% | +0.303 to +1.496 |
| Full | +0.495 | 49/4,291 | +0.514 | 92% | +0.195 to +1.377 |

The [full score](sensitivity.csv) misses the more complete threshold. The early score is unusual under these shifts. Its recovery rate also shows that this interval has large errors. The late score is below the 1st percentile for the A model. The contrast is worth following up, but the early score was noticed only after we examined the two halves.

## Did the mechanism change?

Across [2,786 placements](placements.csv.gz) with enough coverage in both halves, the observed early-minus-late difference was **+1.145**. The absolute 99th percentile with an A loss throughout was **1.570**. Only 6.8% of early-only and 9.3% of late-only A simulations cleared it. The measured pair was closest to the [early-only cloud](scenarios.csv), but the test is too insensitive to claim a switch.

The data also fail to discriminate a local fault from a stellar dimming throughout. Registering an early wing loss would argue against a fault *only* in column 550. It would leave open spillover, correlated motion and a mixture of causes. [Other stars on the same output](../neighbors/findings.md) constrain broad faults. [Image shape](../host/findings.md) is a more sensitive check of a common origin on B. All use the same series selected by its total light. The shifts overlap and do not reproduce the original selection.

The original shifts moved events between halves and allowed different amounts of surviving signal. [Holding the event mix fixed within each half](../transfer/findings.md) also gave a high early score and little power to detect a switch. The [event checks](../epochs/findings.md) found a positive contrast even after removing any two events.

## Do real transits survive?

We tried the same reduction on [12 K2 planet and campaign combinations](controls.csv) covering nine campaigns, omitting the brightest column of each star. Only **Wolf 503 b** passed all coverage and sensitivity requirements. Its 11 transits gave +1.045, with 98.6% recovery of injected proportional losses. K2-406 b had 85% recovery but only 41% of the original signal energy. Other campaigns had low sensitivity and sometimes large errors. One successful control gives little assurance that all real stellar losses transfer faithfully to this statistic.

## Reproduce

Run `python fetch.py` in [five/irregular](../../five/irregular/findings.md#reproduce) for the comparison stamps and complete the [position calculation](../position/findings.md#reproduce). Here run `python wing.py`, `python stability.py`, `python verify.py` and `python plot.py`. [The photometer](wing.py) records the [wing series](cadences.csv) and injection ingredients. [The stability check](stability.py) independently projects all shifts and checks those shared with the original grid. [Verification](verify.py) reads the pixel files, reconstructs the first comparison, injected losses, raw check, omissions and planet controls.

[Both targets](../README.md) · [All results](../../RESULTS.md)
