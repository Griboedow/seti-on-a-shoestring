# Gaia's flagged measurements cluster at predicted eclipses

**Discarding visits with at least seven G detectors flagged as source-mean outliers would erase every measured primary dip in 116 of 437 binaries.** Requiring every G detector's PhotPipe flags to be clear would erase all measured primary dips in 369 systems. This test uses known deep eclipses to measure a selection effect in searches for rare dimming.

Gaia DR4 **publishes these transit fluxes**. [PhotPipe bit 7](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html#epoch_photometry-phot_ccd_proc_flags) indicates rejection when computing mean source photometry. A search can keep such visits separate and check them against other measurements. Bit 6 marks an earlier quality filter.

## Where the rejections fall

We used a [plan fixed before opening the Gaia epochs](https://github.com/Griboedow/seti-on-a-shoestring/commit/576bd52bb5e2c591c0d4ac7f91e1786ce9dc868e). [Graczyk et al.](https://arxiv.org/abs/1108.0446) published the primary eclipse times and periods in **2011**, before Gaia launched. We counted visits within ±0.025 orbit of primary eclipse. Each star contributes its own fraction in that window, so a star with many scans still has one vote.

![Orbital phases of rejected and accepted Gaia G visits and the difference in primary-window fractions](phases.png)

| Comparison | Stars | Flagged in window | Accepted in window | Difference, percentage points (95% interval) |
|---|---:|---:|---:|---:|
| OGLE-III, bit 7 | 378 | 55.48% | 0.27% | 55.2 (52.1 to 58.5) |
| Isolated pairs only | 96 | 56.69% | 0.43% | 56.3 (50.1 to 62.3) |
| Bit 6 control | 362 | 4.61% | 1.01% | 3.6 (2.0 to 5.3) |
| Updated OGLE-IV clock | 378 | 55.39% | 0.18% | 55.2 (51.9 to 58.6) |

The left panels use different vertical scales. The intervals resample stars. We rotated each star's entire sequence by a random phase in 4,096 draws. No draw equaled or exceeded the primary difference. The 99th percentile was 2.3 percentage points. One rotation reached the smaller bit 6 excess. This control uses a different set of stars. Even pre-filtered measurements can coincide with eclipses, so the control is not phase neutral. [Results](phase.csv) · [Per star](contrasts.csv)

## Do both color bands support the dips?

For the 378 qualifying binaries, 947 of 1,823 rejected visits landed near eclipse, compared with 52 of 18,612 accepted visits. Of the rejected visits near primary, 932 fell ≥20% below the star's median G flux and none rose ≥20%. We had both blue (BP) and red (RP) measurements for 773 visits. At least one was missing for 174. **702 of 773** showed the G dip plus ≥10% losses in both BP and RP.

We moved the window a quarter orbit in either direction. Only three rejected visits landed there, and only one had both colors. That visit showed no supported dip. The primary fraction therefore passed the planned comparison, with a weak control. None of the 1,821 accepted visits with both colors in those windows showed a supported dip. [All window counts](windows.csv)

After the first 112 stars yielded no rejected visits at quadrature, we [fixed a second test on 235 unseen IDs](https://github.com/Griboedow/seti-on-a-shoestring/commit/6e3072dbac8299314daf563ef35aa40811bc8a36). **161 of 193** eligible stars had at least one rejected, color-supported dip in the pre-Gaia primary window. Rotations averaged 17.7 stars. None of 4,096 reached 161. In the same stars, eight had such a dip in accepted visits, close to the rotated mean of 7.6. This tests where color-supported dips fall. It cannot establish how often off-eclipse rejects are real. BP and RP share Gaia's scan geometry. Ground-based timing provides the independent check. [Supplement](color_plan.md) · [Counts by flag](colors.csv)

## What would filtering remove?

Across all 459 usable systems, 442 had a scan in the predicted window and 437 had a G dip there. Keeping only visits with clear flags would leave 68 stars with at least one such dip. Of the 369 losing all dips, 331 had support from both color bands before filtering. The 116 systems losing all dips to the bit 7 rule alone are a subset. In mixed visits, some detectors can also carry bit 7. A binary could still be found via its secondary eclipse or measurements outside the central window. [Per-star losses](losses.csv)

We injected a 40% G and 25% BP/RP loss at 64 random phases per star. We also brightened the same measurements by the same percentages. We recomputed the medians on the real visits with flags fixed. Each entry is the fraction of trials with a color-supported dip in the chosen window. Repeated phases on one star share a light curve.

| Visits retained | Injected drop | Unchanged | Brightened |
|---|---:|---:|---:|
| All usable | 90.8% | 14.0% | 5.3% |
| Clear flags only | 78.5% | 5.3% | 0.5% |
| Bit 7 rejects only | 7.7% | 7.2% | 4.0% |
| All visits, 369 loss cases | 91.6% | 13.5% | 5.8% |
| Clear visits, 369 loss cases | 78.0% | 3.4% | 0.1% |

Among the 369 loss cases, 193 reached ≥80% recovery at randomly chosen phases on clear visits and 155 also met the ≤10% zero-addition threshold. This breakdown was selected on the observed losses. Genuine eclipses already present can survive a zero or positive addition. Pooling all usable visits exceeds the 10% zero-addition limit. Clear visits alone recover fewer than 80% of injections. Neither supports a strong negative claim about missed events. The experiment measures recovery conditional on existing flags. How Gaia would flag a new event remains unknown. [Sensitivity](power.csv) · [Individual loss cases](loss_power.csv) · [Trials](trials.csv.gz)

## Sources and scope

[OGLE-IV LMC](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/) lists 57,172 eclipsing systems. Of 25,399 with [OGLE-III](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/) ephemerides, 513 met the [fixed cuts](plan.md), including depth ≥0.60 mag and period 1–20 days. OGLE-III and IV positions agree within 0.20″. We used the older clocks because [Głowacki et al.](https://arxiv.org/abs/2503.15596) also consulted DR3 when expanding their sample.

A unique match within 0.7″ yielded 460 Gaia sources. The 116 isolated matches require separation ≤0.35″ and no other catalog source within 3″. [DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) returned 35,078 visits for 459 sources. A separate DataLink request returned an empty ZIP for Gaia 4651923647242705283, the faintest positional match at G = 21.65. We kept 34,710 visits with a finite time, positive G flux and ≥7 contributing detectors. We converted BJD TCB to HJD UTC, assuming OGLE uses UTC. Residual timing errors and blended neighbors can weaken the match.

A rejected visit needs ≥7 astrometric detectors with flag 128 and all others clear or 128. Accepted visits have only zeros. The bit 6 control requires ≥7 pre-filtered detectors and no bit 7. We report the 8,706 remaining visits separately as mixed. The primary and control tests require ≥20 accepted visits and ≥1 of the respective flag class. Each band needs ≥15 positive finite fluxes to define its own median across usable visits.

[Mowlavi et al., Table 5](https://arxiv.org/abs/2211.00929) compare binary catalogs. [Acri](https://doi.org/10.5281/zenodo.23848517) examined other quality bits in aperiodic dippers. Our [earlier flare study](../../parallax/flags.md) saw bit 7 on positive peaks. The comparison here measures losses on known deep eclipses. It gives no incidence or false-positive rate for unknown or aperiodic signals.

## Reproduce

From the repository root with the [dependencies](../../requirements.txt) active, run `python secondlook/epochs/verify.py`. The independent check uses [OGLE clocks](clocks.csv), [Gaia cones](cones.csv.gz) and [transit columns](epochs.csv.gz). It rebuilds the match, bit classes, heliocentric times, counts, rotations, bootstrap and injections.

```sh
export OPENBLAS_NUM_THREADS=1
python secondlook/epochs/measure.py
python secondlook/epochs/colors.py
python secondlook/epochs/plot.py
python secondlook/epochs/verify.py
```

For a fresh archive reduction, first run `python secondlook/epochs/catalog.py` and `python secondlook/epochs/fetch.py`. Check [OGLE files](ogle_files.csv), [matches](sample.csv) and [Gaia batch hashes](files.csv) against the archived inputs. These data come from OGLE and ESA's Gaia mission, processed by the Gaia Data Processing and Analysis Consortium.

[Project](../../README.md) · [All results](../../RESULTS.md)
