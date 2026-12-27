# Does TESS see the same dip as NEOWISE?

**Reanalysis · 27 December 2026** · [Plan](plan.md) · [Frozen predictions](forecast.csv) · [Optical decisions](tests.csv)

**TESS showed no matching dimming in five usable tests. A sixth dip remains untested.** The two deepest infrared dips appeared to remove 58% and 57% of W1 light. TESS changed by less than 0.1% at both times. All six infrared images failed an image-quality check associated with smearing. The evidence favors instrumental errors. Brief events lasting seconds can still disappear into a two-minute integration.

![Flux losses for the same stars in matched infrared and optical exposures. Positive losses mean dimming.](timing.png)

Each row compares a 7.7-second NEOWISE exposure to the TESS integration containing its midpoint. Gray points repeat the optical test at ±6, ±12, ±24 and ±48 hours. The gold marker gives the minimum optical amplitude. Both reductions must also pass the noise test. The two panels have different scales.

## The prediction

[Paz et al., §1.2](https://doi.org/10.3847/1538-4365/ae562f) describe VarWISE quality cuts, including removal of poor frames, unusual profile fits and extreme W1 outliers. [IRSA](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html#low_qual_framesets) warns that low image quality can indicate smeared images. [Capistrant et al.](https://arxiv.org/abs/2209.03379) examined WISE colors of TESS dippers. [Tzanidakis et al., §4.6](https://arxiv.org/abs/2508.03964) compared optical events to infrared measurements at a cadence of months. We used the midpoint of each suspect scan to predict when a second observatory should see the same dip. A single observed event cannot establish aperiodicity.

We combined the [MIT two-minute target lists](https://tess.mit.edu/public/target_lists/target_lists.html) in sectors 1–81 with their [observing spans](https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv). At absolute ecliptic latitudes 80–89.5° both satellites returned frequently. The brightness and ≥4-sector cuts left 11,913 targets. A unique [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940) counterpart, astrometric cuts and the Gaia variability veto left 7,783. We put 7,516 without a Gaia neighbor inside 8″ and within three magnitudes first, then ranked by sectors × exp(−0.4 × |Tmag − 11|), breaking ties by TIC. Gaia's lack of a variability flag does not ensure a quiet light curve.

**We searched 276 stars.** We processed ranked blocks 1–28 through Gator, 501–596 through an asynchronous TAP query launched while the first stream was active, then 29–180 through a second TAP job after repeated service errors. The last job finished at 12:36:43 UTC, leaving time for optical tests. Every star in the three blocks returned data. Ranks 181–500 and 597 onward have no light curves here. This is a throughput-limited sample, weighted towards bright, repeatedly observed stars. There are 125 northern and 151 southern ecliptic targets, each assigned 20–38 sectors. Of 7,872 star–sector assignments, 1,472 contain at least one returned frame.

The 311,231 [source rows](infrared.csv.gz) span 13 December 2013 through 1 August 2024. Overlapping cone rows correspond to 311,219 distinct pairs of a star and a frame.

We matched [NEOWISE-R single-exposure sources](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) within 1.5″ after proper motion and parallax. Each star contributes once per frame to the [coverage table](summary.csv). The no-counterpart count means the cone returned a source outside the match radius. Ambiguous matches have their own row. Frames with no catalog entry in that cone are uncounted. Scheduled overlap only identifies possible optical coverage.

| Star–frame pairs | Full histories | In scheduled TESS spans |
|---|---:|---:|
| No counterpart within 1.5″ | 544 | 94 |
| Multiple counterparts | 2 | 0 |
| Saturation | 4,163 | 724 |
| Solar-system flag | 1 | 0 |
| Missing or imprecise photometry | 755 | 110 |
| Comparison | 264,086 | 44,053 |
| Suspect | 41,668 | 7,348 |
| **Total** | **311,219** | **52,329** |

## From scans to optical tests

We required ≥50 comparison scans and robust fractional scatter ≤4% in W1 and ≤6% in W2. The [flag rules](plan.md#infrared-selection) combine frame quality, contamination, moon masks, fit multiplicity and reduced chi-square. They approximate only part of the VarWISE screen. Each noise scale was the largest of the robust scatter, 1.8% and the formal error in units of baseline flux. The thresholds were ≥12% and ≥4 noise scales in W1, ≥8% and ≥2.5 in W2, with agreement to within 12 percentage points. The bands share one spacecraft and image fitting.

Nine stars lacked 50 comparison scans and one failed the scatter cut. The remaining 266 stars had median robust scatter of 1.22% in W1 and 1.59% in W2. Deep triggers were about **441 times as frequent on quality-zero frames as on comparison frames** before imposing isolation. Neighboring measurements and star-specific artifacts make the trials dependent.

| Eligible frames on quiet stars | History | In scheduled spans |
|---|---:|---:|
| Comparison | 152/263,914 (0.058%) | 26/43,991 (0.059%) |
| Frame quality zero | 3,996/15,719 (25.421%) | 704/2,952 (23.848%) |
| Other suspect | 47/21,964 (0.214%) | 7/3,809 (0.184%) |

The 4,195 triggering frames became 4,161 [triggering scans](counts.csv) on 210 stars. Only 55 stars had exactly one. Fifty passed the same-scan consistency veto, 42 were bracketed on clean scans within one day, and six fell in scheduled TESS spans. All six were flagged. There were no isolated clean comparisons in those spans. We also retained one flagged brightening and one additional flagged weaker dip after [removing duplicate targets](candidates.csv). The eight predictions were frozen at 12:37:18 UTC, before accessing TESS photometry.

### Why the infrared dips look instrumental

All six main [frames](exposures.csv) had image quality `qi_fact = 0`, a [warning for possible smearing](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html#low_qual_framesets). The three deepest also had two fitted sources. As a secondary check, we compared [image metadata](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_1c.html) in the same scan within 20 frame numbers. The six images had 18.64–22.48 effective noise pixels in the point-spread function. The 99 [neighboring frames](adjacent.csv) with positive quality scores ranged from 12.70 to 14.87. Five scans contributed those comparisons. All 20 available neighbors for TIC 198412165 had quality zero. These are engineering comparisons of different patches of sky, and the quality score itself depends on image properties.

All eight positions have one [AllWISE counterpart](nearby.csv) within 10″, each within 0.09″ after proper motion. None appears in the [VarWISE Pure or Extended cone results](context_queries.csv). Catalog absence has limited meaning here because the survey filters some polar regions and bad frames. Only TIC 300651835 had nonzero AllWISE contamination flags (`d0p0`). These older catalog values provide context only.

## The optical check

For the independent [SPOC two-minute products](https://archive.stsci.edu/missions/tess/doc/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf), we applied the [NEOWISE midpoint correction](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html#mjd) of −0.57 ± 0.25 seconds at all overlapping dates. We converted UTC to barycentric dynamical time using the projected position of Earth. We took the closest TESS midpoint within 60 seconds. In TESS a zero quality bitmask indicates a usable cadence, while a zero NEOWISE frame score indicates a problem. Both aperture and corrected fluxes and errors must be finite and positive, with CROWDSAP ≥0.75. Baselines require ≤2% robust scatter and ≥20 good points on each side from ten minutes to six hours. Both reductions of the same pixels must dim by ≥5% and ≥5 noise scales, taking the largest of the robust scatter, formal error and 0.1%.

The TESS files matched every requested TIC, sector, camera and CCD. The original positional cross-check compared different epochs. Propagating Gaia DR3 to the J2000 positions in the [FITS headers](files.csv) resolves the offsets to less than 0.003″ in each case. This checks catalog identification. It cannot localize a transient in a TESS pixel. The estimated target fraction was 93.6–99.7%.

TESS midpoint offsets below are relative to the corrected infrared time. Positive flux losses mean dimming. Values for the control brightening and weaker dip are shown separately in the last two rows.

| TIC | Class | Sector | W1, W2 loss | TESS time offset | Aperture, corrected loss |
|---|---|---:|---:|---:|---:|
| 141768040 | Flagged | 36 | 58.1%, 61.3% | −9.7 s | −0.043%, −0.017% |
| 370100428 | Flagged | 4 | 56.7%, 57.8% | +6.8 s | +0.037%, +0.070% |
| 300651835 | Flagged | 66 | 52.6%, 59.7% | −0.4 s | Scattered light |
| 388182039 | Flagged | 1 | 32.5%, 38.2% | +16.8 s | −0.021%, −0.004% |
| 259006174 | Flagged | 41 | 14.7%, 20.6% | +49.1 s | +0.242%, +0.266% |
| 198412165 | Flagged | 14 | 14.3%, 17.9% | +18.2 s | −0.276%, −0.171% |
| 289580577 | Brightening | 80 | −12.4%, −23.0% | +42.6 s | −0.139%, −0.089% |
| 348898031 | Weaker dip | 38 | 9.5%, 14.6% | +54.9 s | −0.040%, −0.090% |

The largest corrected primary loss, 0.266%, was 1.42 noise scales. TIC 300651835 had quality 4096 ([SPOC Table 32](https://archive.stsci.edu/missions/tess/doc/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf), scattered light exclusion) and no corrected flux. Neither control passed its signed test. There were zero passes in 35 usable [time shifts](controls.csv) on the six main stars and 14 usable shifts on the two controls. Of 64 shifts, six lacked a cadence within 60 seconds and nine failed quality. Repeated shifts on one star are dependent.

## Sensitivity

We scaled the measured flux on one scheduled scan at a time in both bands, keeping the surrounding record fixed. A scan enters the comparison class if it has any clean frame. A negative loss is a brightening. The first recovery column requires a qualifying scheduled frame. The second keeps the deepest such event only if that scan also passes the full isolation, timing, consistency and anchor requirements.

| Scan class | Imposed loss | Scans | Above thresholds | Isolated and bracketed |
|---|---:|---:|---:|---:|
| Suspect | 0% | 5,747 | 688 (11.97%) | 6 (0.10%) |
| Suspect | 15% | 5,747 | 4,957 (86.25%) | 488 (8.49%) |
| Suspect | 30% | 5,747 | 5,610 (97.62%) | 540 (9.40%) |
| Suspect | -30% | 5,747 | 226 (3.93%) | 4 (0.07%) |
| Comparison | 0% | 40,932 | 46 (0.11%) | 0 (0.00%) |
| Comparison | 15% | 40,932 | 40,149 (98.09%) | 7,437 (18.17%) |
| Comparison | 30% | 40,932 | 40,914 (99.96%) | 7,579 (18.52%) |
| Comparison | -30% | 40,932 | 12 (0.03%) | 0 (0.00%) |

**The single-scan rule has a large cost.** Existing excursions veto most new events. Across the 46,679 scheduled eligible scans of quiet stars, even 30% losses rarely survive the full test. Among the 56 stars with no existing deep triggers, recovery was 481/628 (76.6%) for 15% injections into suspect scans and 533/628 (84.9%) for 30%. The corresponding clean figures were 7,437/8,166 (91.1%) and 7,579/8,166 (92.8%). These [conditional recoveries](ir_power.csv) depend on the absence of all other triggers.

For TESS we injected 20% losses centered on each infrared midpoint and integrated the overlapping part of the nearest two-minute exposure. Both 120-second and 600-second events passed in [5/5 usable primary tests](optical_power.csv), or 5/6 including the excluded cadence. Ten-second events passed in 0/5. Zero additions and reversed signs passed the loss test in 0/5 each. The two control timestamps showed the same duration dependence. Five successes at these particular times give little precision about recovery elsewhere.

The injections alter measured flux and retain the errors, sample selection and flags. No new source extraction was simulated. Both TESS products receive the same conservative aperture dilution. With less than 10% recovery of isolated 30% losses across all suspect scans and a raw zero-addition trigger rate above 10%, the search cannot constrain how often these events occur.

## Reproduce

From the repository root with [the pinned dependencies](../../requirements.txt), run the independent offline calculation.

```sh
OPENBLAS_NUM_THREADS=1 python isolated/infrared/verify.py
```

The check reconstructs the sample from [assignments](assignments.csv.gz) and [Gaia matches](gaia.csv.gz), redoes the infrared cuts and injection tests from [the cone data](infrared.csv.gz), calculates the optical overlaps and losses from [the cadence extracts](cadences.csv.gz), and checks controls and the [prediction manifest](predictions.sha256). It does not import the search scripts. The pre-optical manifest SHA-256 was `cf127ced65f59c0d5ddc0f7630e9350d063d22f323cde27f148bd8e0475afcd4`.

For the original calculation, run these scripts inside this directory.

```sh
export OPENBLAS_NUM_THREADS=1
python infrared.py
python optical.py
python plot.py
```

For a live archive refresh use a separate copy without the old prediction manifest. `sample.py` rebuilds the roster and `products.py` reads the SPOC file versions. `fetch.py` requests the successful [inventory](inventory.csv) from [IRSA](https://irsa.ipac.caltech.edu/docs/program_interface/TAP.html). To reproduce the original batched transport, run `fetch.py 1 28 1`, `blocks.py 501 596` and `blocks.py 29 180` in place of the generic downloader. Run `infrared.py --ingest` before `optical.py --fetch` and `context.py`. The latter two fetch the matched TESS files and catalog context. [Original file identifiers and checksums](files.csv) are preserved. Live products and service availability can change.

Data from NASA's NEOWISE and TESS missions, [IRSA](https://irsa.ipac.caltech.edu/), [MAST](https://archive.stsci.edu/missions-and-data/tess), ESA Gaia and the Gaia Data Processing and Analysis Consortium.
