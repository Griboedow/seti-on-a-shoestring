# An eclipse near the K2 pointing cycle

**One of 2,902 rejected K2 signals near the pointing cycle or its harmonics predicted a Gaia eclipse.** Later observations from Palomar show both minima of this known eclipsing system. Across all periods we matched 29 rejected detections to 28 distinct Gaia sources. The ground test supported 15 of those sources. Several are well away from the original K2 target.

![The K2 period pileup peaks around 5.88 hours. EPIC 228810481 lies on its shoulder. Later green and red band data show two minima per Gaia cycle.](roll.png)

[Prediction](plan.md) · [K2 selection](k2.csv.gz) · [Sky and timing matches](pairs.csv) · [Earlier identifications](context.csv) · [Ground test](ground.csv)

## A period just over one minute away from the spacecraft cycle

The K2 telescope used small thruster firings at roughly six-hour intervals to control drift. This creates a strong concentration of spurious periods. [Dattilo et al. §2 and Table 3](https://arxiv.org/abs/1903.10507) labeled threshold-crossing events during rapid visual inspection. Their **J** label means “junk” for planet selection. It includes stellar variability and instrumental effects. There is no recorded individual reason for this rejection.

[EPIC 228810481](https://exoplanetarchive.ipac.caltech.edu/overview/EPIC%20228810481), also TIC 98717870 and 2MASS J12260280−0620297, is [row 15445](https://github.com/aedattilo/models_K2/blob/388b509ff92effe9e1fcdb27d61e76d08a7726a3/K2_candidates.csv#L15446). Its K2 period of 0.246489917 days is 0.53% above our 0.2452-day roll reference, a difference of 1.86 minutes. It lies outside the sharp central spike in the figure. We do not know that the spacecraft period caused the rejection.

* At 186.511695°, −6.341520°, [Gaia DR4 3584453574938389248](gaia.csv#L303) is 0.24 arcsec from the K2 position. The [public row query](example.adql) runs at the [ESA archive](https://gea.esac.esa.int/archive/). Its fitted period is 0.24649966 days. The listed K2 event fell 0.01765 cycle, about six minutes, from primary eclipse. [Gaia DR3](dr3.csv) already recorded a 0.24650043-day eclipse period. The AAVSO International Variable Star Index lists entry 4918359 as class E at 0.2465 days under the Gaia DR3 name.
* Among **1,062 ZTF measurements**, 60 dates sampled the primary eclipse window. The star was 0.269 mag fainter there than on 148 dates around quadrature. The early and late differences were +0.247 and +0.290 mag. A quarter-cycle shift gave −0.218 mag. The second dip falls close to the Gaia secondary prediction. No ZTF timing parameter was fitted.
* We checked the EPIC, TIC, 2MASS and Gaia identifiers, the [VSX position](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=186.511695%20-6.34152&-c.rs=30) and [Chen et al.'s periodic ZTF catalog](https://arxiv.org/abs/2005.08662). The [30 arcsec catalog query](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/249/18&-c=186.511695%20-6.34152&-c.rs=30) returned no row. The catalog has limited southern coverage. The ground result here tests a preassigned phase at a known variable.

## Which rejected events have an independent counterpart?

We used 25,170 J rows on 25,103 distinct EPIC IDs from fourteen K2 campaigns. Each [Gaia model](gaia.csv) was evaluated at the listed K2 time after converting TDB to TCB. We allowed period ratios ½, 1 or 2 within 0.05% and phase error ≤0.05 cycle from either eclipse. No period adjustment was allowed. Gaia observations can overlap K2. The ground sample starts in 2019.

| Original label and period range | K2 rows | With a Gaia eclipse model within 30″ | Period and epoch agree | Of these within 2″ | Quarter-cycle matches |
|---|---:|---:|---:|---:|---:|
| J, roll band | 2,902 | 65 | 1 | 1 | 0 |
| J, other periods | 22,268 | 138 | 28 | 18 | 0 |
| E, roll band | 57 | 29 | 24 | 17 | 0 |
| E, other periods | 1,716 | 526 | 409 | 354 | 6 |
| C, planet candidates | 1,023 | 4 | 3 | 0 | 0 |

Moving every position two arcminutes north gave zero J matches and two E matches. The 19 close J matches are consistent with the named stars. The other ten lie 3.92–26.53 arcsec away. For example, EPIC 201443885 and 201444097 both match the same source, at 10.62 and 0.18 arcsec respectively. No pixel-level source assignment follows from these separations.

Existing explanations are common. Of 28 distinct sources, 22 already have eclipse frequencies in [Gaia DR3](dr3.csv) at the same identifier and within one arcsecond. Frequencies can differ between releases. Three EPIC IDs already appear as false positives in the [NASA K2 catalog](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html). Four early J rows have EA or EB labels in [Armstrong et al.'s K2VARCAT](https://archive.stsci.edu/prepds/k2varcat/). Our [inventory](context.csv) includes other detections of the same Gaia period and checks [Lehmann & Vanderburg's illustrated pairs](https://zenodo.org/records/10998726). The labels apply to different selection tasks.

## A later check at Palomar

The [25 selected J sources and ten binary controls](targets.csv) follow the fixed ordering in the plan. We kept [13,854 J measurements and 7,690 control measurements](photometry.csv.gz). We averaged magnitudes relative to each ZTF object's median by UTC date in the predicted window and around the two quadratures. Passing required sufficient dates, a projected frequency error ≤0.05 cycle, positive differences in both halves and a one-sided Mann–Whitney p ≤0.002.

* Of 25 J sources, **15 had adequate support and all 15 passed**. Twelve lie within two arcseconds of the K2 position. Three lie 7.61, 11.39 and 16.83 arcsec away. Five additional targets had no usable measurements and five lacked adequate phase or date coverage. Three of the original 28 sources fell outside the 25-source cap.
* Seven of ten binary controls had support and passed. No quarter-cycle prediction passed in either sample. Injecting 0.1 mag at 256 phases per source recovered 2,741 of 6,400 J trials and 1,472 of 2,560 controls. Existing variability stays in the injections. Unsampled trials count as failures.

The tests favor bright, stable, well-sampled variables. Cadence, correlated measurements, phase drift and blending can bias the rank test. Catalog omissions are uninformative. These counts cannot estimate the fraction of all rejected events that are real. No unusual explanation is needed.

## Reproduction

The [ESA footprint](footprint.adql) covers level-five HEALPix cells and their neighbors. Of 133,120 Gaia eclipse IDs, 8,300 had a level-twelve cell center within four arcminutes of a target. We used the catalog coordinates for the final cones. [Fourteen IDs](unlocated.csv) lacked a joined position and were excluded. We did not propagate proper motions. [Gaia's documented scan artifacts and duration error issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#NullOrInconsistentValuesVariTables) motivate caution. Duration errors are unused.

Run `python secondlook/k2/verify.py` from the repository root with the [repository dependencies](../../requirements.txt). It independently checks the reduced sky geometry, time conversion, target selection, Palomar ranks and injection counts. Rebuilding the sky search also requires astropy-healpix 2.0.1. The [ZTF request log](ztf.csv) includes response hashes. Live archives can change.

```sh
cd secondlook/k2
python archive.py && python compare.py ztf
python context.py && python palomar.py && python plot.py && python verify.py
```
