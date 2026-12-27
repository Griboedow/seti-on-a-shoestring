# The first six hours can hide a two-day dip

**We found no qualifying dimming in 62,654 overlapping TESS windows.** We also found a way to miss real events in this test. A 48-hour dimming that reaches 10% depth can average just 2.5% during the first six hours. Requiring a 3% loss in that bin throws it out.

We [tested this explanation](ramps.md) on the same stars after seeing the first results. We kept the depth, scatter, stability and bin-count requirements. We moved just the two mandatory low measurements six hours inward. On **408 trials** with a two-day, 10% simulated loss, joint recovery went from **1 to 294**. No real dimming passed the revised test either.

## The cost of accepting shorter evidence

These [paired trials](ramps.csv) use 102 primary stars at two placements and two phases, keeping all 408 tests in the denominator. Only 390 had enough coverage. We scored the nearest fixed two-day window, breaking a timing tie toward the earlier start. A pass requires the same window in both reductions.

| Simulated full length | Peak loss | Require outer bins | Require next bins inward |
|---|---:|---:|---:|
| No injection | 0% | 0 | 0 |
| 24 h | 20% | 0 | 0 |
| 36 h | 20% | 0 | 179 |
| 48 h | 10% | 1 | 294 |
| 48 h | 20% | 175 | 360 |
| 72 h | 10% | 348 | 348 |

The inner rule also accepted **179 shorter events**. A passing window alone cannot establish that the dimming lasted 48 hours. A measured duration needs the actual start and end of the fade.

## Separate stars

After the first 544 products, we [fixed a new test](holdout.md) on 256 previously unopened targets, 64 per CCD. Service failures interrupted the [additional sample](held_stars.csv.gz) at 36 products, distributed 5, 2, 21 and 8 across CCDs 1–4. This is a small, unbalanced check in the same sector. Ten stars passed the primary cut, 24 entered the blended group and two were too crowded.

* On the primary stars, [joint two-day recovery at 10%](held_trials.csv) rose from **0/40 to 31/40**. Nine of ten stars gained at least one recovery. This clears the 40 percentage point prediction. The inner rule also accepted 20/40 simulated 36 h events at 20%.
* On blended targets the count rose from 2/96 to 70/96, helping 18 of 24 stars. Neither group lost a recovery among these trials.
* Neither rule gave a real joint pass of either sign in the additional [1,700 two-day windows](held_counts.csv). The [gap tests](held_gap.csv) also found no joint pass. These measurements share observing conditions with the first search.

## Looking across an interruption

![A centered two-day trapezoid straddles five missing bins. Six-hour measurements directly beside the break recover most deep simulated losses. Requiring both outer bins as well misses every two-day case.](gap.png)

Between the two TESS orbits there were five consecutive six-hour bins without sufficient data, BTJD 2782.25–2783.50. We counted a bin only with at least 90 good two-minute measurements. The [spacecraft schedule](../../isolated/infrared/times.csv) includes part of an edge bin. This is a 30-hour gap in our **binned series**.

The continuous scan had no support for a midpoint within 12 h of BTJD 2783. We then [fixed a second test](gap.md) using the two nearest bins on each side of the interruption. On the primary stars, **0/102** two-day, 20% injections centered at the break passed both reductions. The corresponding three-day result was **93/102**. At the two-day duration the profile has nearly recovered in the outer bins. Keeping only the nearest bin on each side restored **82/102**.

Neither edge rule passed on the actual data in both reductions. For each rule, 99 primary and 344 blended targets had usable edges. No joint event appeared at eight shifted mock interruptions either. Only 375 primary and 1,369 blended star–offset combinations were usable per rule. The mock intervals can overlap the real gap. [Edge results](edges.csv) · [Simulated recoveries](edge_power.csv)

## How much sky was tested?

We [specified](plan.md) 1,770 sector 54 camera 3 targets at TESS magnitude 13.5–15.5, toward the original Kepler field. The first 742 requests in TIC order returned a result or logged an error before we paused. Repeated archive HTTP 503 responses persisted through ten retry passes. We froze **544 downloaded products** in [603dc85](https://github.com/Griboedow/seti-on-a-shoestring/commit/603dc85). This uneven subset is concentrated on CCD 1. The [inventory](stars.csv.gz) gives the full queue and a SHA-256 value for each included product. A blank entry covers failed and unreached targets. Of 10,276,160 two-minute rows, 9,555,808 contributed to [53,838 bins](bins.csv.gz).

| Estimated target share of light | Stars | 2 days | 3 days | 4 days | 6 days |
|---|---:|---:|---:|---:|---:|
| At least 75% | 102 | 4,782 | 3,950 | 3,158 | 1,626 |
| 25% to below 75% | 350 | 17,173 | 14,332 | 11,568 | 6,065 |
| Below 25%, excluded | 92 | — | — | — | — |

The numbers in the four right columns count [supported starts](coverage.csv), with many windows sharing the same measurements. Simple aperture photometry (SAP) and corrected photometry (PDCSAP) share pixels. We scored them separately. In the [blended comparison](blends.md) we divided fractional SAP changes by the estimated target share. This assumes steady neighbors. A contaminant can mimic or magnify a change.

## Independent measurements

[All six continuous-window passes](windows.csv) were **brightenings** in blended SAP light curves. Both [selected controls](forecast.csv) failed in PDCSAP. The estimated target gains were 131.7% versus 36.2% on TIC 63211875, and 12.0% versus 0.2% on TIC 27530405. Both discrepancies exceed three percentage points. Neither can be explained by applying the simple dilution correction alone.

The [IRSA archive](cones.csv) gave 231 rows for TIC 63211875 and none for TIC 27530405. The [usable night](nights.csv) at the first forecast was 0.019 mag fainter in g. At a control time 60 days earlier it was 3.12 mag brighter in g and 2.78 mag brighter in r, both on one night. The source is the known dwarf nova **V1504 Cyg**, KIC 7446357, [VSX 12424](https://www.aavso.org/vsx/index.php?view=detail.top&oid=12424). [Cannizzo et al.](https://doi.org/10.1088/0004-637X/747/2/117) studied its repeated Kepler outbursts. We assign no subtype to this episode. No window provided two-night confirmation. [Photometry](palomar.csv) · [Window tests](tests.csv)

We checked the shutter convention against the archive heliocentric time and converted each midpoint at Palomar to BJD TDB. Reference nights exclude the entire sector and the test interval itself, including when shifted. We kept each object and band separate, counting supporting nights only once across bands.

## A crowded exception

The only SAP-only fade at the real break came from **TIC 28226575** in the exploratory inner pair. It failed the joint test. [VSX 541264](https://www.aavso.org/vsx/index.php?view=detail.top&oid=541264) already identifies KIC 11775689 as a rotational variable. The [Gaia field](exception.md) has eight other sources within 21″. We [fixed a separate check](exception.md) before looking at this star on the ground.

Native SAP fell by 5.13% and 6.00%. PDCSAP was 0.30% brighter and 0.85% fainter. The reported sky fell by about 75% on both sides. All [92 comparison stars](peers.csv) on the CCD showed reduced sky levels. Two also had ≥3% aperture losses on both edges, zero in corrected light. A changing background and dilution are material here. This does not establish a causal mechanism.

Palomar recorded the target in **both bands inside the interruption**, within two hours of its midpoint. Relative to 74 g and 79 r reference nights, g was 0.012 mag fainter and r was 0.003 mag brighter. Both are within one working error. This favors an instrumental explanation over a deep, uninterrupted target eclipse. One independent night cannot exclude shorter changes elsewhere in the gap.

[Ground query](exception_cone.csv) · [Observations](exception_observations.csv) · [Nights](exception_visits.csv) · [Shifted tests](exception_checks.csv) · [Analysis](exception.py)

## Sensitivity away from the break

In the [original experiment](injections.csv) we allowed any tested width with midpoint within 12 h of BTJD 2776. Both reductions had to pass the same window. We give all primary stars as denominator even though only 99 had a possible window.

| Peak loss | 2 days | 3 days | 4 days | 6 days |
|---|---:|---:|---:|---:|
| 10% | 1/102 | 88/102 | 88/102 | 82/102 |
| 20% | 86/102 | 91/102 | 93/102 | 85/102 |

We integrated a trapezoid over each six-hour interval, assumed a constant contaminating flux in SAP and imposed the full change in PDCSAP. This measures selection on delivered photometry. The pipeline might attenuate a real loss during extraction or conditioning. Negative input depths in the tables test recovery of brightenings. Repeated trial times on the same stars are dependent. We cannot infer a population rate from these counts.

## Reproduction

From the repository root with the [pinned packages](../../requirements.txt), run `python -Werror daylight/survey/verify.py`. This [offline replay](verify.py) checks the continuous and gap results, a direct independent count of supported windows, the profile integral, all injection tables, frozen nominations and ground measurements.

To rebuild from public data, work inside this directory. [Acquisition](acquire.py) uses the [MIT list](https://tess.mit.edu/public/target_lists/2m/all_targets_S054_v1.csv) and SPOC products on MAST. The snapshot mode verifies only the frozen subset and leaves published tables intact. Retry after an archive outage. The optional `--mast` flag requests the same products through the MAST download API.

```sh
python acquire.py --snapshot
python scan.py
python bridge.py
python ramps.py
python freeze.py
sha256sum -c forecast.sha256
python ground.py
python exception.py
python holdout.py --acquire --snapshot
python holdout.py
python plot.py
python verify.py
```

[Continuous scan](scan.py) · [Gap scan](bridge.py) · [Ingress test](ramps.py) · [Forecast merge](freeze.py) · [Ground test](ground.py) · [Plot](plot.py)
