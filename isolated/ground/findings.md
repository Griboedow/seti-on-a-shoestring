# Ground photometry predicts both northern eclipse sequences

**Both apparent one-off losses repeat.** The strongest periods from the Zwicky Transient Facility (ZTF) agree with separate TESS fits. The ground forecasts put the original Gaia and TESS visits inside the primary windows. Both ground light curves also show a second minimum away from half phase. Fresh TESS data confirm those secondary forecasts. Ordinary eclipsing binaries, likely eccentric, explain both systems. We find no evidence here for an unexplained isolated dip.

**TIC 256299188 is already an eclipsing binary in [EMONT GOLD v1.1](https://doi.org/10.5281/zenodo.24886983).** Jose Montes lists Gaia DR3 2258964167029150208 as EMONT V54499, 0.013″ away, with an r-band period of 40.9658047 d. Its primary period is a known result. Its secondary depth field is zero with phase 0.5, which does not establish an absence. The distinct test is whether the ground-derived timing, including a second minimum at phase 0.460, predicts independent space observations. For TIC 229944268, Gaia DR3 2251955536316460160, our checks found no matching published period. We claim no priority for either system.

![ZTF phase folds and enlarged eclipse windows with independent Gaia and TESS times](phase.png)

## From Palomar to space

The [plan](plan.md) fixed the targets and search. We knew the targets had concurrent Gaia and TESS losses. The [ZTF forecasts](https://github.com/Griboedow/seti-on-a-shoestring/commit/6aa8afa) were locked before inspecting their times or the separately [locked TESS periods](../repeat/locked.csv). Catalog checks delayed by archive errors finished after the forecast. All times below are BJD TDB. Epoch digits preserve predictions rather than measurement precision.

| TIC | ZTF g + r exposures used | Period (d) | Primary epoch | Full width | Points / deep nights | Median loss |
|---|---:|---:|---:|---:|---:|---:|
| 256299188 | 1,192 + 1,248 | 40.965954 | 2458974.021135 | 8.64 h | 20 / 12 | 16.7% |
| 229944268 | 1,268 + 1,403 | 22.462614 | 2458774.017780 | 3.84 h | 29 / 13 | 21.2% |

| TIC | Gaia visit | Offset (h) | TESS frame and offset (h) | Independent TESS period (d) | Independent epoch and offset (h) |
|---|---:|---:|---|---:|---|
| 256299188 | 2458851.224850 | +2.438 | S20, 2458851.219264, +2.304 | 40.971906 | 2458769.198870, +0.180 |
| 229944268 | 2458818.903159 | −0.956 | S19, 2458818.906608, −0.874 | 22.461377 | 2458841.402856, −0.066 |

Offsets are observed minus predicted. Gaia sampled +0.564 and −0.498 half widths from center. The first TESS frames contain those same visits, so they add no independent cycles. The other TESS sectors give periods differing by 145.3 and 55.1 parts per million. See [times](counterparts.csv) and [all ranks](test.csv). The 81.94 d alias for the first star also includes all three times. It loses support when folding the full ground data.

### Predicting the second minimum

The secondary windows were chosen from ZTF residuals after comparing the primary results. We [froze them](secondary.md) before opening TESS sectors 40–55. The [independent test](../secondary/findings.md) retained the original periods, phases and timing tolerances. See the [event counts and shifts](../secondary/summary.csv).

| TIC | Secondary phase | Full width | Deep points / total | Deep nights | Median ZTF loss | Fresh TESS events supported / measurable | TESS center offset |
|---|---:|---:|---:|---:|---:|---:|---:|
| 256299188 | 0.460240 | 9 h | 10 / 10 | 6 | 17.3% | 6 / 6 | +0.758 h |
| 229944268 | 0.716010 | 3 h | 26 / 28 | 11 | 7.6% | 8 / 12 | −0.024 h |

These labels identify the two forecast windows. Sparse in-box medians depend on the sampled eclipse phases. Phase offsets by themselves cannot give a unique orbit.

## Checks and limitations

* [IRSA](requests.csv) returned 5,609 g and r measurements from March 2018 to October 2025. We removed 497 flagged rows and one beyond 1.5″, retaining 1,003 and 1,010 observing nights. Exposure midpoints reproduce the archived heliocentric times within 0.004 s. Both folds populate every bin at approximately one primary width per bin, 114 and 141 bins. Sampling still misses many individual cycles.
* [Box searches](periods.py) tried 1,027,652 and 1,037,394 periods. The clipped scores were 45.8 and 55.9. The best half or double period scored 33.8 and 45.2, and the strongest daily aliases 6.8 and 11.2. The grid maxima have no single-trial significance interpretation. Separate [g and r scans](colors.csv) recover each period at rank one. Applying either color's box to the other gives a score of at least 30.6.
* Fixed 15% injections lasting 2.88 h were recovered directly in both stars at rank one for 2.71828 d and rank two for 11.37 d, with [122 and 18](injections_256299188.csv) affected measurements for the first star and [87 and 24](injections_229944268.csv) for the second. This checks selected signals at the actual sampling. It gives no general completeness bound.
* [Odd and even cycles](controls.csv) both show losses. The four pooled median position shifts relative to nearby out-of-eclipse exposures of each object ID are under 0.019″. The nearest other [Gaia DR3 detections](neighbors.csv) lie 13.05″ and 6.92″ away. Unresolved blends remain possible.

## Why the deepest two points disappear

Two clean-flag r detections 41 seconds apart at phase 0.639 of TIC 256299188 appear 52% and 50% fainter. They have the two largest PSF fit chi and sharpness values in this object ID. TESS missed that visit. We kept both points in the original search and [specified an image check](pair.md) before reading the frames.

![Images, mask positions and aperture recovery of the anomalous pair](pair.png)

The [two exposure catalogs](pair_psf.csv) each fit two positions in a distorted core, separated by 2.04 and 2.22 pixels respectively. The four closest control exposures each have one. The [pixel masks](pair.npz) mark both positions without a bad-pixel flag. The [3-pixel aperture](pair.csv) retains 92.9% and 91.2% of comparison light. The 6-pixel aperture retains **99.1% and 100.6%**. Three of five neighboring comparisons were measurable on the first frame and all five on the second, each within 10% of baseline. This is a split image extraction. The precise origin of the distortion is uncertain.

## Prior evidence and reproduction

[Kostov et al.](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/279/50) include TIC 256299188 among unvetted targets in Table 2. Neither star appears within 40″ in their period tables 3 and 4, [Tang et al.](https://doi.org/10.3847/1538-3881/ae18c4) or either the [original](https://doi.org/10.3847/1538-4365/ae6eee) or [corrected](https://doi.org/10.3847/1538-4365/aebf96) Liu table. [TEQUILA](https://doi.org/10.1051/0004-6361/202555521) has nearby [master entries](tequila.csv) at 4.95″ and 39.64″ without periods. [Catalog queries](catalogs.csv) and [additional checks](prior_matches.csv) cover Chen, ATLAS, ASAS-SN, VSX, Gaia variability, Villanova, NASA TOI, EMONT and OpenAlex. SIMBAD was inaccessible. Empty searches can miss prior identifications.

The [southern duplicate](../repeat/host_plan.md) motivated an additional check of all [TIC](tic_neighbors.csv) and [Gaia DR3](neighbors.csv) entries within 40″. The cones contain 4 and 12 stars, including the targets. [ExoFOP and NASA](planet_checks.csv) show no TOI for any of the 16. ExoFOP independently matches all 16 TICs to the same Gaia IDs. [Roth et al.](https://doi.org/10.3847/1538-4365/ae5b6c) cover southern sectors 1–13. None of these IDs appears in their 11,143 candidate or 411 single-transit rows. We also checked all 10,925 usable positions in Table 1. Table 2 has no coordinates, so we used only its IDs. As a control the same parser finds both southern TICs, 150322222 and 150322220. The northern null reflects survey coverage.

[Lookup results](neighborhood.csv) give source hashes, counts and nearest distances for both Liu editions, the [Oddo correction](https://doi.org/10.3847/1538-4357/ae82f4), [RAVEN](https://doi.org/10.5281/zenodo.19661443), [Occulta](https://doi.org/10.5281/zenodo.24440416) and other public compilations. [Another 21 VizieR tables](cone_checks.csv) returned no source in either cone. Blank fields denote unavailable checks. The [T16 index brackets](t16_brackets.csv) show adjacent published IDs for each query, with zero at the end of a list.

From the repository root, run `python isolated/ground/verify.py` with [project dependencies](../../requirements.txt). It independently checks the saved observations, every reported trial window, injections, centroid vectors, image apertures, space timings and recorded neighborhood checks offline. Rerun `neighborhood.py` for fresh catalog queries. To repeat the full search use a separate checkout because the scripts regenerate the forecast files.

```sh
cd isolated/ground
export OPENBLAS_NUM_THREADS=1
python acquire.py
python prepare.py
python periods.py
python periods.py --inject
python colors.py
python compare.py
python prior.py
python precedents.py
python neighborhood.py
python images.py
python apertures.py
python plot.py
python pair_plot.py
python verify.py
```

[ZTF DR24 documentation](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) and [Masci et al.](https://doi.org/10.1088/1538-3873/aae8ac) describe the Palomar data accessed through NASA/IPAC IRSA. We used ESA Gaia data processed by DPAC, NASA TESS data from MAST, AAVSO VSX and CDS VizieR. The EMONT subset in the comparison table is adapted from [Jose Montes, GOLD v1.1](https://doi.org/10.5281/zenodo.24886983) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
