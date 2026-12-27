# Do distant reference frames help on a separate set of variable stars?

27 December 2026, 13:01 UTC. **A method check using known variables.** The three [long-window recoveries](../sky/findings.md) came after seeing the short-window data. The question here is whether the same change helps at a different set of positions. We know the Gaia data, classification flags, times and predicted detector geometry. We have not examined their TESS photometry. No candidate or priority claim will be made from these stars.

## Previous work

[Gaia's classifications](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html) already mark every target as variable and two as ECL. See the [previous catalog and primary-source review](../sky/plan.md), including [Skydex](https://github.com/macrogrants/skydex/blob/7348e4bc2c620949f99f571c6ccecbaf8e8b8701/findings/gaia-dr4-allsky-epoch-astrometry-photometry-survey.md) on phase matches and [Pieck](https://doi.org/10.5281/zenodo.25540774) on artifacts. Our [previous eclipsing-binary test](../../secondlook/flags/findings.md) used flagged ground data. We checked these Gaia IDs against Skydex paths and our previous reports. The [target list](ranked.csv) includes the coordinates and classifications. [Additional aliases](names.csv) come from MAST and VizieR. Existing variable labels stand. The distinct quantity here is the **paired change** in TESS recovery at the exact same Gaia times under two reference intervals.

## Fixed comparison

1. Use every single three-color loss in the [four regional scans](../sky/coverage.csv) and [sector 20](../january/coverage.csv) on TESS silicon that failed the original catalog screen. All 16 are comparison stars. Include the two labeled eclipsing binaries and both count misses. No ranking or period search. No other sources.
2. Use the same TESScut calibrated images. Test the original [short](../sky/frames.md) and [long](../sky/hours.md) reference windows at every position without recentering. For the common endpoint, count a loss at five or more units in both reductions, at most one pixel from the star, with ≥7 valid field apertures and <2 field losses. Require the central time to be at least three seconds from a nominal edge. Compare only centers usable by both methods. Tabulate both, short alone, long alone and neither. The prediction is **more recoveries with distant flanks**. Retain all failures and unusable cases.
3. Separately require the long-window adjacency and factor-of-two depth checks. Compare each method on the same offsets of ±2, ±4, ±6, ±8 and ±10 days. A stricter long match needs ≥5 valid controls with no common-endpoint hit under that method. Report the same central sensitivity to synthetic 40, 300 and 1,800 second drops, keeping the original reference frames. These tests use correlated reductions. Varying stars may be dim on other days too.
4. No inference about the prevalence of eclipses or the discovery sample. A loss at an already identified variable is a calibration and must stay out of any count of new leads.

13:03 UTC. Fifteen exact Gaia ID matches in TIC and DR3. Five 35″ cones include VSX entries, including a different ID near Gaia 4756133950524299904. No exact ID counterpart for 4756520944247485568. The TIC and 2MASS name searches in prior repository reports and Skydex paths returned no more cases. All positions remain in the method comparison. The on-chip count and classification are fixed in the two files below.

- `83337b2b9852e10f3f77245c55efbb420c0af64352d2f7a36290f6926129314e  isolated/baseline/ranked.csv`
- `3604c79b6f6763c504bf25b617c60b96cb86f8c77d2bcc703c7559ba91890d14  isolated/baseline/names.csv`
