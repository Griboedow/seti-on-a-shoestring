# The clock was real, but whose was it?

**Gaia matched one of 129 Kepler event trains in the primary sample.** The eclipsing binary is 23.47 arcsec from the Kepler target. The original Kepler team's tables already connect the target to this binary through two other stars. A separate ground search for 13 deeper signals had few opportunities to test a repeat.

![The source of the matched period lies east of KOI 4182.01. In a separate test, most of the largest Kepler events are difficult to recover from the ground.](replay.png)

[Plan](plan.md) · [Kepler selection](kepler.csv) · [Gaia pairs](pairs.csv) · [ZTF test](ground.csv) · [Five searches](../README.md)

## A signal next door

At KOI 4182.01 (KIC 9541089), the catalog period is 0.536650896 days. Gaia DR4 source **2080249027360395904** has period 0.536649873 days and an eclipse only 0.00672 cycle from the predicted phase. Its position at 297.283885°, +46.117999° is within 0.26 arcsec of the catalog position of [KIC 9541127](https://keplerebs.villanova.edu/overview/?k=9541127), a known eclipsing binary. The geometry is consistent with contamination.

The sky map shows the search radius and the [two intermediate Kepler targets](context.csv). Dotted lines mark [Coughlin's published period and epoch matches](https://github.com/JeffLCoughlin/EphemMatch/blob/9178ff30c5916d3459c63a222abf6f6f42cd713b/AllMatchesSorted.txt#L393-L412) between KOI 4182.01 and KICs 9541094 and 9541163. Solid lines mark [Thompson et al. Table 8](https://content.cld.iop.org/journals/0067-0049/235/2/38/revision1/apjsaab4f9t8_mrt.txt), which names KIC 9541127 as the likely contaminant of both. Table 8 does not list a direct attribution for KIC 9541089. Our independent timing match completes the picture without establishing a unique source by pixel photometry. We stop here.

In the additional flagged group, KOI 4078.01 matched Gaia DR4 2075109639449777664, 10.77 arcsec away. Its Kepler disposition already records a centroid shift. The [published matches](https://github.com/JeffLCoughlin/EphemMatch/blob/9178ff30c5916d3459c63a222abf6f6f42cd713b/AllMatchesSorted.txt#L7509-L7519) include KIC 5649836 at the same period. Neither case warrants a new anomaly claim.

## What the flags mean

The [DR25 paper](https://arxiv.org/abs/1710.06758) describes tests for instrumental shapes, coincident events and missing data. One or more individual events failed one of these tests. The object can still be an ordinary binary or even host a planet. We selected the original non-transit-like flag with no secondary, centroid or ephemeris-match flag, keeping later revisions visible. This is a test of a filter, not an assertion that all 129 signals were discarded as instrumental. The [catalog columns](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) supply the period, epoch and duration. No refitting was allowed.

| Kepler group | Rows | Gaia eclipse model within 30″ | Time and period match | After ¼-cycle shift |
|---|---:|---:|---:|---:|
| Primary | 129 | 5 | 1 | 0 |
| Other event flags | 30 | 1 | 1 | 0 |
| Strong short-period secondary controls | 722 | 332 | 286 | 5 |

Of the 286 control matches, 257 were within two arcsec. A two-arcminute northward shift produced no matches. We searched [Gaia DR4 eclipse models](gaia.adql) at the published sky positions, with no correction for missing proper motions. We tested period ratios ½, 1 and 2, both eclipses and the specified phase tolerance after time conversion. The [nearby subset](gaia.csv) preserves all 340 distinct model IDs found around the targets or shifted positions. Different period distributions and sparse sampling make the secondary controls unsuitable as a completeness estimate for the primary sample. Catalog absence gives no upper limit.

## Can Palomar see the deeper events?

The [13-object inventory](inventory.csv) includes eight entries in the Villanova eclipse catalog. Four rows have current candidate or confirmed status, with one overlap. We retain all these as comparisons. The Gaia match above was far too shallow for this arm. ZTF provided **30,708 usable measurements for 11 objects**. Only five met the phase coverage and timing criteria, all already in the binary catalog. Neither of the two remaining unlisted false positives could support a decision. KOI 5792.01 had two observed cycles. KOI 8069.01 had no usable measurements.

* At [KOI 3538.01](https://keplerebs.villanova.edu/overview/?k=8668810) two observations in a single predicted eclipse give a 44.32% loss, close to the Kepler depth of 44.56%. The known binary offers a useful check on the dates. One cycle cannot demonstrate repetition.
* The lowest rank, 0.0050 for [KOI 340.01](https://keplerebs.villanova.edu/overview/?k=10616571), missed the family threshold of 0.00385. At that known binary, 22 of 28 sampled cycles had a positive average loss. We did not change any threshold.
* Across all 13, [artificial dips](sensitivity.csv) had sufficient sampling in 41.9% of placements. Full recovery was 10.1% at the original depths and 24.2% at a fixed 5% depth. This uses 256 phases per object, multiplying the observed normalized fluxes inside each box, with zero successes for empty data. Existing variability stays in the trials. The fractions measure the decision rule on recorded observations. They omit losses of detections below the survey limit.

We followed the [earlier timing check](../../outside/ztf/prepare.py) and added half the exposure to each ZTF MJD before barycentric conversion. For each phase we gave each observed cycle equal weight. The timing uncertainty at the last accepted exposure assumes independent period and epoch errors. The phase rank counts ties and the tested phase. Finite box widths can leave almost identical shifts, especially in sparse data. This conservative rank is a screen, not a calibrated probability of an astrophysical signal.

## Reproduce

Run `python blind/clocks/verify.py` from the repository root for offline checks on the Gaia geometry, event means and shifted-box weights. The [cycles](cycles.csv), [ground requests](ztf.csv) and [Gaia rows](gaia.csv) document the comparison. The [archive script](archive.py) uses ESA, NASA Exoplanet Archive and IRSA. The inventory records Villanova values and links as inspected on 27 December 2026. Catalogs and live dispositions can change. To rebuild with [these dependencies](../../requirements.txt), run the following.

```sh
python blind/clocks/archive.py gaia
python blind/clocks/archive.py
python blind/clocks/match.py
python blind/clocks/ground.py
python blind/clocks/diagram.py
python blind/clocks/verify.py
```
