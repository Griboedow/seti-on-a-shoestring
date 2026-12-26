# What survived Kepler's cosmic-ray correction?

The [largest run](extended.md) includes 146 catalog hosts and eight early forecasts. Six had later images, with no repeats on other channels. The numbers below document the original checkpoint.

**Four images survived our outside-transit screen on three stars. None establishes a pulse train.** At mid-transit no event met the image tests for a pulse replacing the blocked light. These results are for the first 71 catalog hosts at a download interruption. The [intake](intake.md) includes 199 hosts. The [plan](plan.md) fixed the image, phase and sensitivity tests before scoring.

A [larger checkpoint of 115 hosts](pair.md) produced four more hits, including two separated by 26 orbital periods to within 11.71 minutes near Kepler-718. Both have image discrepancies. The sections below document the original 71 hosts and their follow-up.

## What was measured?

A transit shows how light from a particular star spreads over the detector. We looked for the inverse of that image in the sum of removed and remaining charge. We separately required positive projections on both corrected and other pixels. Missing measurements, poor templates and fully subtracted flashes are major blind spots.

The [file list](../offaxis/fields.csv) contains 420 usable Q2–9 stamps. Of those, 56 failed the aperture cuts, 89 had too few transit images and 98 failed template quality. The 177 remaining quarters cover **35 hosts**. Different events in one quarter share the same two templates. [Counts by quarter](checkpoint_coverage.csv)

| Test | Exposures | Flag 128 | Projection and removed share | Both pixel groups | Amplitudes agree | Shape passes |
|---|---:|---:|---:|---:|---:|---:|
| Outside transit | 589,243 | 11,752 | 1,006 | 67 | 9 | 4 |
| Transit center | 3,348 | 39 | 7 | 0 | 0 | 0 |
| Opposite phase | 3,195 | 51 | 3 | 0 | 0 | 0 |

The opposite sample is part of the outside set. Only two of the four outside detections retained a projection of eight or more after correction. The two events on Kepler-636 also carry quality bit 2048 for an impulsive outlier removed before cotrending.

## Does the whole stamp support the image?

All four have positive raw-count differences even after a local offset correction. A particle should also leave such a difference. The [pixel list](checkpoint_pixels.csv) shows how a good cosine can coexist with a poor spatial fit. Projection and residual scales below are descriptive, with correlated noise and selection.

| Field | Quarter, cadence | Orbital phase | Raw contrast / local scatter | Remaining image projection, expected / observed | Passes after dropping one aperture pixel |
|---|---|---:|---:|---:|---:|
| Kepler-636 | 4, 11949 | 0.5923 | 10.71 | 1.86 / 3.73 | 7 of 8 |
| Kepler-636 | 7, 25600 | 0.9388 | 21.26 | 2.09 / 2.94 | 8 of 11 |
| Kepler-74 | 6, 22206 | 0.3510 | 11.01 | 3.55 / −0.32 | 1 of 4 |
| Kepler-702 | 8, 31248 | 0.2372 | 7.13 | 1.90 / −0.90 | 0 of 4 |

* **Kepler-636** has two hits on different channels at very different phases. In Q4 an extra pixel outside the aperture received 14.55 electrons/s against 0.88 predicted, about ten local scales of excess. In Q7 one aperture pixel received 68.4 against 35.7. That discrepancy is 7.4 local scales.
* **Kepler-74** lacks the expected extra light. **Kepler-702** has an outside pixel with removed charge of 8.1 electrons/s. It lies just past two other corrected pixels along one column. That pixel failed the clean-reference rule and was excluded from the projection. No single-pixel deletion retained the full cut there.
* No other admitted target on the same channel had the cosmic flag at these times, but only two or three were available per case. [Checks](checkpoint_checks.csv) · [Diagnostic rules](checks.md)

Particles often affect several adjacent pixels. All of these discrepancies weaken a stellar interpretation. We kept the three [phase predictions](checkpoint_forecast.csv) unchanged for independent later observations. Kepler-636 uses the stronger minimum of the two projections, which selects Q4. A [separate off-axis survey](../offaxis/plan.md) excluded these four exposures and their neighborhoods.

## Later test of the first three forecasts

All 24 quarter files for Q10–17 [arrived](priority_files.csv). Thirteen allowed clean transit images. Eight lacked adequate transits and three failed the aperture cut. On channels other than the original one, **zero images passed** among 4,016 eligible exposures at Kepler-636, 18,480 at Kepler-74 and 16,263 at Kepler-702. None could repeat at the frozen phase on two orbits. We retained the full ten-field penalty from the [continuation](../offaxis/continuation.md). These observations overlap the larger analysis and must be counted only once. [Validation](priority_validation.csv)

## Could the screen see its own signal?

In the [measured-background trials](checkpoint_injections.csv.gz), removing only the brightest pixel gave 10,223 recoveries in 11,945 opportunities at 0.5% added light, 11,692 at 2% and 11,700 at 10%. The corresponding transit compensation test recovered 289/659. These are individual exposures before the recurrence test. The trials assume ideal removal of the core and retention of the rest, with the cataloged quality bit forced on. Single-pixel deposits and fully corrected flashes both gave zero passes. Complete removal leaves no independent bright pixels. A real four-pixel particle is more challenging than this single-pixel control.

## Reproduce

Run `python checkpoint.py --restore` in the project environment to fetch the admitted stamps and check their hashes. With cached data use `python checkpoint.py` and `python verify.py`. The [early events](checkpoint_events.csv) and [raw checks](checkpoint_checks.csv) can be examined without downloading images. Run `python revisit.py --restore` for the first three follow-ups. The larger study uses `python acquire.py`, `python scan.py`, `python decisions.py`, `python diagnostics.py` and the same sequence with `--late` after the forecasts are frozen.
