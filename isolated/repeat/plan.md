# Are the simultaneous losses ordinary repeating eclipses?

27 December 2026, 12:36 UTC. **Follow-up after inspecting [the longer baseline](../sky/hours.md).** We found three spatially coincident optical losses in Gaia and TESS and one case without a usable later baseline. This test uses different TESS sectors. No comparison-sector light curves or new ZTF light curves for these stars have been examined. Another analysis is deriving periods in ground photometry separately. Do not use any of its periods to tune this search.

## Previous work

[Prša et al.](https://doi.org/10.3847/1538-4365/ac324a) cataloged TESS eclipsing binaries. The live catalog reports that each of the four IDs below is absent. [VSX](https://vizier.idia.ac.za/viz-bin/VizieR?-source=B/vsx) showed no entry within 35 arcseconds at any position. Gaia DR3 has no NSS flag, DR4 supplies no best class and the three [Gaia bands](../sky/findings.md) show real visit-level structure. We checked our previous reports, the [Gaia all-sky reanalysis](https://github.com/macrogrants/skydex/blob/7348e4bc2c620949f99f571c6ccecbaf8e8b8701/findings/gaia-dr4-allsky-epoch-astrometry-photometry-survey.md) and public Skydex paths by the numeric Gaia and TIC IDs and 2MASS names. Its joint Gaia and ZTF eclipse work concerns other systems. [ExoFOP](https://exofop.ipac.caltech.edu/tess/download_nearbytarget.php?id=256299188&output=csv) lists no TOI for TIC 256299188. Other ExoFOP checks are partial and SIMBAD has been unreliable. An absence here cannot establish novelty.

| TIC and EB lookup | Gaia DR4 | J2000 2MASS J | Excluded sector |
|---|---|---|---:|
| [256299188](https://tessebs.villanova.edu/256299188) | 2258964167029150208 | 18260758+6822233 | 20 |
| [229944268](https://tessebs.villanova.edu/229944268) | 2251955536316460160 | 19130595+6135546 | 19 |
| [375033106](https://tessebs.villanova.edu/375033106) | 5480059965377428096 | 06370411−6048259 | 7 |
| [150322222](https://tessebs.villanova.edu/150322222) | 5481831003731432704 | 06223605−6023416 | 2 |

## Test on unseen observations

1. Use [TESScut](https://mast.stsci.edu/tesscut/) at the frozen Gaia coordinates from [the region](../sky/ranked.csv) and [the final sector](../january/ranked.csv). Cover all other projected sectors in the primary TESS mission, 1–26. Take sectors in order of distance from the original one, alternating targets. Use only frames with quality zero and finite central pixels. Record missing products. The fourth star is a control for the interrupted baseline. A repeat elsewhere cannot repair missing support at the original time.
2. Use fixed apertures of 2 and 1.5 pixels and a local sky outside 3 pixels. Remove only changes slower than an eclipse with a running median of about a day. Use a robust empirical scale per sector with the propagated flux error as a floor. A broad dip should survive both apertures. Record true barycentric times by correcting the TESS position to each star. Save compact measurements. No data from the excluded sectors enter the period fits.
3. Keep the highest numbered **three** available projected sectors per star unseen for testing. Fix these by geometry before examining the light curves. Fit the other sectors for repeated box-shaped losses with durations 1.5, 3, 5 and 8 hours, period 1–100 days. Require multiple events rather than ranking by a single excursion. Allow a half or double period when checking whether times alternate. Compare to the same search on positive excursions. An isolated drop may have no measurable period.
4. Commit best periods and absolute conjunctions before scoring the reserved sectors or consulting the separate ZTF results. Ask whether they predict the original Gaia observation within one fitted duration and an independent dimming at fixed phase. Require a loss in both apertures on ≥2 reserved conjunctions, with ≥2 points in each event, ≥5 empirical units in the combined profile and a stronger loss than 99% of at least 500 supported circular phase translations. Check centers and reference pixels for blends. If only one conjunction is available, mark partial support.
5. Check published periods and aliases again for any strong match. For ordinary periodic eclipses stop at the matched clock. This is a test of a natural explanation. A null result does not imply aperiodicity or an artificial cause.
