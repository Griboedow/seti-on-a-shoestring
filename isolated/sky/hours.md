# Does a dim scan sit inside an hours-long event?

27 December 2026, 12:33 UTC. **Exploratory follow-up.** The short test cannot confirm any of the four losses sustained on ≥7 detectors. That result stands. We have seen the 13-frame residuals and one-day comparisons. In particular, the January residuals rise steadily for several hours, and two fainter stars show a trough across several exposures. Another has too few later exposures. The original software decoded the whole TESScut sector to extract each small window. No flux outside those windows has been analyzed. Freeze this test before using more of the already downloaded movies.

## Prior evidence

[Skydex](https://github.com/macrogrants/skydex/blob/7348e4bc2c620949f99f571c6ccecbaf8e8b8701/findings/gaia-dr4-allsky-epoch-astrometry-photometry-survey.md) used Gaia and ZTF at common *phases*. [Ryan](https://doi.org/10.5281/zenodo.24853835) studied lone TESS transits. [Earlier comparisons](../gaia/plan.md) include ordinary eclipses. We searched our previous studies, Skydex paths and the comparison literature for the numeric IDs and 2MASS names. Gaia DR3 has a match within 0.02″ and NSS = 0 for each. The October 2026 VSX table in the [CDS mirror](https://vizier.idia.ac.za/viz-bin/VizieR?-source=B/vsx) returned no variable within 35″. Gaia DR4 supplies no class. These checks are incomplete. We have no priority claim. An instrumental test of the **four** specified exposures can be made without deciding whether any underlying eclipse is already known.

| Gaia DR4 and DR3 | 2MASS J | TESS sector |
|---|---|---:|
| 5481831003731432704 | 06223605−6023416 | 2 |
| 2251955536316460160 | 19130595+6135546 | 19 |
| 5480059965377428096 | 06370411−6048259 | 7 |
| 2258964167029150208 | 18260758+6822233 | 20 |

The original coordinates are in [the five-visit plan](frames.md) and [the extension](../january/plan.md). The last source has one additional 13.8% drop 14.7 seconds later among 77 comparison stars. It does not meet the two-neighbor veto but should be treated cautiously. An unrelated star brightens by 31.6% in the first field.

## Distinct prediction

A drop lasting hours can depress the short baseline. If so, the target should be fainter at the exact predicted TESS exposure than in both distant flanks. A day-long trend, nearby varying source or a long instrumental excursion could also do so. Use only these four positions and the already fixed exposures. Do not select a different center after seeing the longer movie.

* Use the calibrated TESScut images and a fixed detector grid. For each center take quality-zero exposures with valid central pixels in two reference intervals 10–20 hours before and after the prediction. Require ≥8 on each side and a clean center. Preserve the two-pixel aperture, two reductions, noise floor, centroid and field checks from [the first test](frames.md). Use the same statistic against both flanks, with threshold five in **both** reductions and at least seven usable field apertures. Require at least one immediately adjacent clean exposure within 35 minutes of the central frame also above three in both reductions. Record the full cadence response and difference image. A position farther than one pixel from the loss centroid fails localization.
* Require the inferred missing count rate to lie within a factor of two of the Gaia and color prediction, allowing for the aperture fraction. Use the same Gaussian model and inject 40, 300 and 1,800 s losses. Search for controls at every nonzero **even** integer day shift in the same sector within ±24 days, keeping the detector, masks and baseline rule unchanged. Require ≥5 usable control epochs and none passing the same image, adjacency and localization test for an isolated match. A match also seen at other times warrants a check for ordinary recurrence.
* Compare to the median difference image against the distant flanks. This longer analysis uses the **same central data** as the failed isolated-frame test. It does not provide an independent second TESS detection. For a strong hours-long match resolve aliases and previous work before testing repeats on fresh data. An eclipse would be a normal explanation.
