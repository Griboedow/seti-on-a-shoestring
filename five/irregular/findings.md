# HD 139139 lost light mainly at the ends of the charge trail

**A uniform drop in the readout gain of column 550 is a poor explanation for the 28 K2 dips.** Three bright rows held 48.8% of that column's ordinary light. They carried only **1.6% of the total measured deficit**. Confirmed planetary transits showed the same kind of discrepancy on six other stars. Charge loss before saturation or a fault confined to particular rows remains possible. The data cannot identify a host or establish that a body crossed either star.

![Measured losses by detector row and the fraction of the predicted core loss seen on HD 139139 and six confirmed planet hosts](column.png)

## Why the timing of the loss matters

When a pixel fills, excess charge spreads along the column. A small reduction in incident light can leave filled wells nearly unchanged while the ends of the charge trail shrink. If instead a readout gain changes by the same fraction in every row *after* that spread, the brightest rows should bear a large share of the loss.

The [discovery light curve](https://arxiv.org/abs/1906.11268), [previous pixel studies](plan.md) and [our reconstruction without column 550](../../halo/findings.md) motivated this test. We knew the total dip timing and its concentration in one column. The [first plan](plan.md) fixed how to measure the response inside that column. The same K2 exposures appear in the raw and calibrated counts. The two reductions cannot independently confirm a dip.

## What was measured

We used 3,790 quality-selected exposures, 181 overlapping the [published boxes](../../smear/events.csv). The three contiguous rows with the strongest common lower envelope outside the buffered events were 229–231. The minimum fifth percentile in these rows was 98.6% of the brightest row's median. Their ordinary share of column flux was f = 0.4877.

We measured the full deficit A and the core deficit divided by f, called B, against the same box train after removing slow variation and pointing terms. A loss entirely due to uniform column gain predicts B near A. Both are in units of the tabulated depth scale.

| [Measurement](summary.csv) | A | B | Difference |
|---|---:|---:|---:|
| Calibrated | 0.8812 | 0.0284 | +0.8527 |
| Raw counts including detector offsets | 0.3023 | 0.0116 | +0.2907 |

The calibrated core lost **3.2% of the amount predicted** by the gain model. Its contribution to the whole dip is f × B/A. The calibrated differences were +0.823 and +0.906 in the two time halves. Of 4,308 circular placements only the observed one reached the observed contrast score. Selecting events in the direct image and sharing detector noise make that rank a diagnostic. It cannot give the probability that a detector fault caused the dips.

[Row by row](rows.csv), the full column carried 83.7% of the measured deficit. Rows 228 and 234 alone carried 79.6% in calibrated light and 82.5% in raw counts. We identified those two rows **after** measuring the profile. The figure's uniform model uses median row proportions. The [injections](trials.csv) use the actual proportions at each exposure.

## Could the same test flag real transits?

* On HD 139139 the pooled discrepancy rule flagged **0/256** losses spread proportionally over the column and **256/256** equal total losses confined to other rows of the column. These are imposed changes to measured signals, with the original mask fixed. They do not simulate well overflow. Placements overlap.
* No [initial planetary comparison](summary.csv) satisfied the full sensitivity requirements. The best recovered just 31 of 256 outside-core injections. We recorded an [additional comparison plan](controls_plan.md) before opening the brighter or deeper transit observations. Of 23 requested campaigns, 22 were available. Kepler-3 quarter 7 was missing from the [archive retrieval](extra_inputs.csv).
* All **16 eligible campaigns on six hosts** passed the [pooled discrepancy rule](extra_controls.csv). These were K2-232, Kepler-3, Kepler-13, Kepler-21, Kepler-93 and Kepler-410 A. One Kepler-3 campaign lacked first-half coverage. The remaining 15 also passed both time halves and the raw sign check. The 30-scale total-light cut can remove deep transit samples. Repeated quarters on a star share the same source.
* Replaying the **HD 139139** template at its measured scale instead of each planet's own depth gave 0/256 uniform and 256/256 outside-core flags on each of nine eligible campaigns across Kepler-21, Kepler-93 and Kepler-410 A. The other seven eligible campaigns recovered only 6–56 of 256 outside-core losses at that scale. This comparison checks sensitivity without changing eligibility.

A real transit can produce nearly stationary bright rows. The comparison does not address a local defect, missing charge before it spreads or a mixture of instrumental and sky changes. A simultaneous dip on independent detectors, ideally with the two stars resolved, would be more decisive.

## Reproduce

From this directory use the [project environment](../../requirements.txt) and run the following commands. The first and third commands retrieve public NASA K2 and Kepler long-cadence target pixels from MAST's S3 archive, checking local hashes. The last three commands use local files only.

~~~sh
python fetch.py
python study.py
python controls.py --fetch
python controls.py
python verify.py
python plot.py
~~~

[First reduction](study.py) · [Additional controls](controls.py) · [Verification](verify.py) · [Kepler selection](kepler.csv). Verification refits the target with joint least squares, enumerates all shifts without Fourier transforms and checks a subset of imposed losses by direct refitting. The Kepler snapshot used NASA's cumulative KOI table, confirmed disposition, Kepler magnitude below 10.1 and period below 25 days. The [K2 comparison archive](../../halo_control/archive.csv) supplies the other ephemerides.

[Five follow-ups](../README.md) · [Candidate review](../../review/README.md)
