# Kepler-731 and Kepler-856 complete the eight forecasts

**Neither early flash repeated at the predicted phase.** The two remaining hosts add 116 later orbital windows on different detector channels. Across all eight nominated hosts we now have **zero matching flashes in 715 windows**. This includes the [previous 599](extended.md). The initial survey still covers 146 of 199 planned hosts, with 78 usable for the image comparison.

The [original plan](plan.md), [batch rules](batches.md) and [eight phases](https://github.com/Griboedow/seti-on-a-shoestring/blob/491e14c/dropped/forecast.csv) predate this retrieval. We used the same DR25 image test, ±1.5 long cadences, with two matches on different orbits required. A flash had to leave a consistent stellar image in both corrected and unaffected pixels. The two early events already had [image problems](early_checks.csv). Kepler-731 lacked expected exterior light and Kepler-856 had one particularly bright exterior pixel.

| Host | Usable quarters on other channels | Outside-transit exposures | Within the phase window | Distinct orbits | Matches |
|---|---:|---:|---:|---:|---:|
| Kepler-731 | 5 | 15,619 | 270 | 95 | 0 |
| Kepler-856 | 2 | 7,733 | 62 | 21 | 0 |
| Previous six | 24 | 79,570 | 1,713 | 599 | 0 |
| All eight | 31 | 102,922 | 2,045 | 715 | 0 |

All [16 quarterly files](remainder_files.csv) were available. Four failed aperture or crowding cuts and one lacked sufficient transits. Four more used the discovery channel. The [remaining seven](remainder_coverage.csv) yielded no [qualifying event](remainder_events.csv) at any orbital phase. An empty event table is expected. Both corrected phase ranks are one because even a shifted phase has zero qualifying repeats.

## Could a real flash have been missed?

For the two new hosts we had **108 clean injection slots** at the nominated phases. Under the original model of removing the brightest pixel only and setting the flag, we recovered 105/108 artificial flashes at 0.5% added light and 108/108 at 2% and 10%. Across all eight hosts those counts are 629/672, 672/672 and 672/672. Complete removal and single-pixel particle controls gave zero at all three strengths. The [counts by host](all_eight.csv) include these phase-specific injections. [Separate simulations](remainder_injections.csv.gz) use four fixed comparison phases.

A window can contain several exposures, lack a clean injection slot or miss a narrow pulse. The numbers constrain detectable, repeating flashes under this image model. They do not exclude sporadic events or charge lost from every pixel.

## Reproduction

Run `python dropped/remainder.py` from the repository root in the [project environment](../requirements.txt). It verifies the original nominations, downloads or checks the 16 files by digest and calls the existing image, phase and sensitivity routines. It leaves the original [six-host checkpoint](windows.csv) unchanged. Reproduce that checkpoint separately with the [earlier instructions](extended.md#reproduce-the-largest-sample).
