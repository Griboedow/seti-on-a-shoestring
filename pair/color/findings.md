# LHS 1817 has no clear W1 counterpart to the weak later W2 signal

Across 21 visits in 2014–24 the [paired scans](target.csv) give **+0.153% in W1 and +0.621% in W2** at the [2010 W2 peak](../../epoch/fits.csv). The ratio 0.246 falls below the [planned range](plan.md) of 0.5–1.5 for comparable fractional modulation. W1 is too uncertain to exclude a much weaker counterpart.

![The 3.4 and 4.6 micron projections vary between visits. Both are positive on average in each group. Only eight visits can be used without partially saturated frames.](color.png)

## How stable is the result?

We paired detections by star, scan, frame, time and position before averaging. We fitted an intercept and two harmonics separately in each band and visit. Each projection is the signed first cosine divided by the fitted mean. Visits have equal weight. For the primary 7% W1 saturation ceiling we retained 285 frames in 267 scans, including 135 partly saturated W1 frames. W2 had to be unsaturated.

* [All four groups](mask_scores.csv) have positive means. The weakest W1 group averages +0.110%, exceeded or matched by 1/94 eligible field stars and 0/59 within 0.2 W1 magnitude of 7.98. The primary comparison falls short of 100 eligible controls and of the 99% rank requirement. W2 beats all 94. The perpendicular W1 sine has a negative minimum of −0.032%.
* [Removing any one visit](omit.csv) gives a ratio of 0.162–0.359. Removing visit 3 or 12 breaks W1 positivity in one group. W2 stays positive in all groups. Across visits, the standard errors of the means are 0.163 and 0.173 percentage points for W1 and W2, respectively. These describe scatter and omit shared calibration errors.
* At the [10% ceiling](mask_counts.csv) the ratio is 0.239 and 5/125 field stars, including 4/79 close in brightness, equal or exceed the W1 score. The 0% and 3% ceilings both leave just 77 usable scans in eight visits. No early even visit survives. We cannot repeat the test on unsaturated data alone.
* Two [supplementary reductions](scores.csv) give W1/W2 projections of +0.150%/+0.606% on [earlier paired frames](paired.csv) with looser cuts and +0.188%/+0.636% using the [W1](../../losscolour/fits.csv) and [W2](../../floor/fits.csv) single-harmonic fits on common visits with different frame masks. They reuse observations.

## Would the test recover a shared signal?

We injected the four observed W2 group means into each eligible star's W1 scans and used the target's W2 means as reference. [Recovery counts](mask_injections.csv) compare each injected star with all remaining untreated controls.

| W1 ceiling | Unchanged | Half strength | Same strength | Double strength | Second harmonic only |
|---|---:|---:|---:|---:|---:|
| 7%, omitting the 100-control requirement | 1/94 | 11/94 | 32/94 | 0/94 | 1/94 |
| 10%, all requirements | 2/125 | 33/125 | 80/125 | 1/125 | 2/125 |

All primary trials fail the control count. The upper ratio bound rejects strong injections by design. Explicit weighted refits reproduce these counts. Injections hold weights and selection fixed after detector readout. They cannot reconstruct [saturation response](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_2.html) or recover missing frames. The rank is descriptive for a selected binary with shared pointing and timing. Neither this test nor the [W2 result](../../five/remnant/findings.md) identifies a physical cause.

## Reproduce

From this directory, run `python score.py --full`, `python score.py`, `python check.py` and `python plot.py` for offline results from [all visit fits](fits.csv.gz) and [archived frames](../../phase/neowise.csv). To rebuild from [IRSA](https://irsa.ipac.caltech.edu/TAP/), first run `python download.py` and `python fit.py`. Then run the same commands with `python check.py --raw` for independent normal-equation refits. The [12 query batches](inputs.csv) cover the target and [256 comparison stars](../../floor/controls.csv). Query identifiers and row counts match the earlier manifests, while response hashes differ. Each response is checked against its own retrieval hash. All coefficients in CSV files are fractions.

[Two targets](../README.md) · [Earlier checks](../../five/README.md)
