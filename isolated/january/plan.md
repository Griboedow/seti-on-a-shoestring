# The end of the Gaia window

27 December 2026, 12:23 UTC. Exploratory extension of the two frozen samples. While checking the dates after both scans we noticed that the original sector 19 cutoff (23 December 2019) leaves some Gaia DR4 visits after the cutoff. The [MIT schedule](https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv) includes a sector 20 orbit from 24 December to 6 January. This extension was chosen with the Gaia losses and dates in view. We have not projected these positions onto the sector 20 detector or inspected the comparison images.

## What is new here?

The [catalog-first](../gaia/plan.md) and [visit-first](../sky/plan.md) literature checks apply. The latter includes a study of Gaia and ZTF *phases*. The question here is whether the specific half-hour image at TESS also lost light. We checked the Gaia classes, coordinates, our repository, and [Skydex paths](https://github.com/macrogrants/skydex/tree/7348e4bc2c620949f99f571c6ccecbaf8e8b8701). Of the six later deep losses in the regional test, none satisfy its catalog screen. One is already classified ECL (2253088376890879488). Keep those losses out of the follow-up.

Only **Gaia DR4 2258964167029150208** qualifies, from the targeted test. Position 276.531656°, +68.373130° at J2017.5. It is NON_VARIABLE and unclassified, which does not rule out an eclipse. Gaia transit 124796498678687253 lost 17.87%, 18.26% and 17.68% in G, BP and RP, with eight AF outlier bits and an additional processing flag. The published G minimum differs from its median by less than 2%. An ordinary eclipsing binary or a sample acquisition problem is plausible. SIMBAD, variable catalogs and aliases need checking before any identification or priority claim. An unavailable service is an open question.

## One extension, no threshold changes

* Apply the [original cuts](../gaia/plan.md) and [geometry](../gaia/coverage.py) to **all** events from the two selections in sector 20. Preserve the earlier tables. Report primary and comparison counts in this sector separately. If the projection misses the detector, stop.
* If covered, freeze the rank and use the exact [TESS frame rule](../sky/frames.md), including two date shifts, eight neighbors, two reductions and duration injections. Use [the detector and field checks](../sky/detectors.md) unchanged. A shared loss at TESS would be an astronomical lead only after resolving time alignment, source localization, known variables and comparable control losses.
* Before following any positive signal into repeat searches, check previous measurements and record a separate discriminating prediction. The timing window was extended after seeing the Gaia event. Do not combine its results with the original sample as if the wider window had been chosen in advance.

## Locked prediction

12:24 UTC. [The projection](coverage.csv) gives camera 4, CCD 1, about 160 pixels from the closest edge. [One target](ranked.csv), SHA-256 `b152ff1f578c085b3ca2e02954d771a009c05d94eae6c8f551efd8609efa2554`. Its TESS spacecraft time is JD 2458851.224714 TDB. Test the central frame and both one-day shifts without searching adjacent frames for a better match. Four additional sector 20 positions on silicon fail the frozen catalog screen. No sector 20 images have been read.
