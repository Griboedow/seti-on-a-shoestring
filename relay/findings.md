# A test of interplanetary light at 357 stars

**None of the ten published directions passed the later Kepler test.** The most promising direction in the early data was Kepler-11 d → c. In the later data the star had almost exactly its usual brightness at the predicted times. The strongest later contrast came from Kepler-27 d → c and ranked 0.0426 against a required 0.005. Its rank after accounting for the ten predictions was 0.426.

![The ten selected contrasts all weaken in the second half. No corrected or aperture flux rank enters the green decision region.](forecasts.png)

## What would we see if a beam missed its receiver?

If illuminated planets merely brighten and fade in their own orbits, adding their light can create apparent peaks when they line up. We used the [four-time difference](protocol.md) to suppress those peaks. We compared the star to itself one orbit of planet A away and one orbit of planet B away, then added back the brightness at the combined shift. A signal confined to the times when both planets are in position could survive that subtraction.

For each ordered pair we calculated when both planets cleared the stellar disk, the receiver was closer to Earth and a ray toward Earth missed its limb but passed within 2° of the connection. We used nine times within each exposure. Thousands of circular shifts of this schedule establish a reference distribution under the assumption that its position within each quarter is exchangeable. Stellar rotation, data gaps and transit masks can violate this assumption.

## Results

The [2,738 early](early_files.csv) and [3,018 later files](late_files.csv) contain 23,140,833 rows, including gaps and flagged exposures. The catalogue had 899 planets and 1,578 directions. In Q0–8, 993 directions at 262 stars met the coverage requirements. We [published ten forecasts](https://github.com/Griboedow/seti-on-a-shoestring/commit/b14b7d5) before downloading Q9–17. The orbital elements themselves come from full-mission catalogues. The held-out measurements were the later off-transit light curves for this experiment.

- In Q9–17, 1,106 directions at 279 stars had enough coverage. The [ten predictions](checked.csv) accounted for 417 episodes and 2,117 contributing exposures. All ten had enough observations. Five had positive standardized contrasts and only two had positive direct sums. A positive contrast can come from the reference times being unusually faint.
- Of the [960 directions at 254 stars observable in both halves](population.json), we averaged the product of the two scores within each star, then across stars. The mean was +0.0431 with a rotation scatter of 0.0403. A fraction 0.1422 of the trials matched or exceeded this value, using a common shift for directions at the same star in each quarter.
- Repeating the ten schedules on [aperture flux, sky and detector positions](channels.csv) gave no aperture-flux rank below 0.11. At Kepler-334 the second centroid coordinate and the corresponding pointing correction both had small one-sided ranks, 0.0066 and 0.0059. We inspected several channels and both coordinate signs are possible. These are diagnostics of possible pointing sensitivity.

## Could a real signal disappear?

Yes. With 300 parts per million of additional flux at every predicted alignment, the [early sensitivity experiment](../relay_tests/findings.md) passed 77 of 96 cases. In a separate trial that scaled the flux to each star's noise, narrowing the simulated half-angle from 2° to 0.5° cut the recoveries from 74 to one. Period ratios near integers can place a true brightening in a subtracted control. These trials test a specific geometry and threshold. They omit the competition for a place in the ten and the later repetition requirement.

[Published orbital solutions](../nodes/findings.md) changed some predicted times substantially. Of [four further forecasts](../nodes/test/findings.md) using those models, only one had sufficient coverage and none passed. A striking later contrast for Kepler-27 in that separate test prompted a [minute-by-minute image check](../aperture/findings.md). The star was already fading. Our [survey-wide check](../bias/findings.md) found that a transit mask on a sloping light curve can mimic a peak or a dip. Replacing the median by a fitted line changed six of the ten early selections. It did not lead any of the original ten to pass.

See the [reproduction guide](README.md), [early](early.csv) and [late](late.csv) results, [late quarter contributions](late_quarters.csv) and [frozen inputs](lock.json). After the two survey runs, use `python channels.py` and `python figure.py`. The channels script verifies the primary ranks before reporting the other fields. The [paired-flash search](../passage/findings.md) asks a different question of the same photometry.
