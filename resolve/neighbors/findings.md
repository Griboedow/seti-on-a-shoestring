# Did the HD 139139 dips recur elsewhere on K2 channel 42?

**Two shared faults fail their predictions for the full sequence.** The 28 published dips register at +0.887 of their listed depth in HD 139139's summed raw counts. Other rows on the same physical column register +0.0034 of the loss expected for a uniform offset. The median of 22 similarly bright stars on this output gives −0.080 for a fault in their brightest columns. A local fault remains possible.

## Two predictions on the same exposures

[Rappaport et al. §4](https://arxiv.org/abs/1906.11268) checked ten nearby stars. We excluded all ten from both primary comparisons. A [later campaign study](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) counted dips across bright stars. Our [plan](plan.md) instead specified where and how many raw counts should go missing at the [published times](../../smear/events.csv). This complements tests of [smear](../../smear/findings.md), [gain](../../five/irregular/findings.md) and [the target's two saturated ends](../../pair/ends/findings.md).

We checked [all 408 stamp geometries](geometry.csv) on module 13 output 2 in the [EVEREST C15 list](https://github.com/rodluger/everest/blob/master/everest/missions/k2/tables/c15.stars). We matched exact exposure IDs using the target's barycentric clock. All [selected stamps](stars.csv) retained over 87% of the squared template weight before detrending. We removed daily spline and pointing terms from both signal and template, with no brightness clipping.

* **Column 550.** A 200 ppm dip corresponds to about 5,902 raw counts at the target, or 492 per recorded pixel if spread evenly over its 12 pixels in this column. The scale uses the off-event median total calibrated flux, integration time and gain. EPIC 249673195 and 249645244 cover rows 622–631 and 948–954. We weighted the two regions equally. Six overlapping pixels in EPIC 249673118 matched exactly on common exposures and were counted once. The previously checked EPIC 249704360 at rows 255–261 gives −0.0015 separately.
* **Bright columns.** A unit fault removes the listed fraction of each star's total light from its own brightest column. We chose the column outside the events and two adjacent exposures on each side. All 22 comparisons have Kp 8.5–10.5 and distinct columns. Fourteen show a flat bright core by the planned three-row criterion.

| Raw measurement | Loss scale | Shifted 5th to 95th percentiles | Positive | Upper rank of 513 |
|---|---:|---:|---:|---:|
| Target sum | +0.887 | −0.119 to +0.119 | 1/1 | 1 |
| Other rows of column 550 | +0.0034 | −0.0085 to +0.0079 | 2/2 | 127 |
| Brightest column, median | −0.080 | −0.135 to +0.141 | 7/22 | 435 |
| Flat cores only | −0.065 | −0.135 to +0.142 | 4/14 | 399 |
| Whole stamps, median | −0.059 | −0.085 to +0.100 | 9/22 | 449 |

For each primary comparison the [decision rule](results.csv) recovered 512/512 imposed half-depth and full-depth sequences, flagged 4/512 unchanged placements and 0/512 reversed sequences. Adding normalized off-column pixel shares as pointing controls gave −0.049 for the bright columns. The known target is a positive control selected for these dips. Injections are linear additions at fixed masks and pointing, without simulating charge transport, requantization or censoring.

## Could a few events behave differently?

[Omitting any one dip](omissions.csv) left the target between +0.875 and +0.908. The largest term supplied 11.2% of the pooled target numerator. The three largest together (17, 19, 24) supplied 28.8%. Fitting those three separately left +0.865 for the others, +0.0011 for column 550 and +0.056 for the bright columns.

![Detector positions and sensitivity by event](neighbors.png)

The [follow-up plan](event_plan.md) tested each dip after projecting out the other 27. For each of 56 comparisons the upper envelope equals the measured scale minus the third-lowest eligible shifted scale, using a one-sided 0.05/56 tail among up to 4,307 placements. We required at least 80% of unchanged placements to give an envelope below one and at most 1% of full injections to do so.

* [Column 550](events.csv) passed the sensitivity rule with an envelope below one for **27/28 dips**, including 16 below half. Event 19 gave 0.099. Event 13 remained unresolved at 1.041 with only 2.6% power.
* For bright columns **only event 17** passed the sensitivity rule, with an envelope of 0.619 and 90.5% power. A shared bright-star fault confined to a minority of dips remains possible.

These are fractions of the **listed** depths. Exposure masks vary and cyclic shifts overlap, so the extreme tails do not establish exact simultaneous coverage. The unit miss rate follows from the same shift order statistic and provides no independent calibration. These checks use the same spacecraft. They cannot establish a sky origin, identify which star dimmed or rule out a defect confined to the target.

## Replay

From this directory with the [repository dependencies](../../requirements.txt), run the offline checks on the archived [pooled placements](placements.csv.gz) and [individual placements](event_samples.csv.gz).

```sh
python compare.py
python verify.py
python check_events.py
python plot.py
```

To rebuild, optionally refresh headers with `python fetch.py --geometry`, then use the [K2 pixel archive](https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c15/249700000/06000/ktwo249706694-c15_lpd-targ.fits.gz) and [27 file hashes](files.csv) (241 MiB).

```sh
python fetch.py
python extract.py
python compare.py
python events.py
python verify.py --raw
python check_events.py --raw
python plot.py
```

Direct least squares reproduced the raw injections and sampled placements on all stamps, each defining event tail and the omission fits. A second run reproduced all saved tables byte for byte.

[Both targets](../README.md) · [All results](../../RESULTS.md)
