# Kepler-718 did not repeat on the other detectors

The [earlier pair](pair.md) missed 26 orbital periods by 11.71 minutes. Both images came from detector channel 29. At the [frozen phase](forecast.csv) we found **zero qualifying images in 202 orbital windows** with data on three different channels. The five usable later quarters on those channels gave 593 exposures within the ±1.5-cadence tolerance. This argues against a reliably repeating, detectable pulse of the specified form. It cannot exclude a transient or a signal that the cleaning pipeline removes completely.

**Update, 27 December 2026.** [The two remaining stars](remainder.md) add 116 windows and no repeat. The six-host results below are included in that total.

## How many shots did the test have?

We held all early cuts fixed through an [archive interruption](batches.md). The last complete early prefix contained 146 of 199 hosts, 980 retrieved image series and 405 usable quarters on 78 stars. The comparison below counts each exposure once. The 71- and 115-host checkpoints are subsets and include three already tested forecasts.

* In 1,388,222 early measurements outside transit there were ten qualifying images on eight stars. Kepler-731 showed very little exterior light where the stellar template predicted 8.03 noise scales. At Kepler-856 a single exterior pixel reached 9.47 scales. Neither star had later data in this run. [Image checks](early_checks.csv) · [Pixel data](early_pixels.csv)
* For the other six nominees all eight later quarters were retrieved. Only 24 quarters passed the cuts **and** used a different channel. They cover 79,570 exposures, including 1,713 at the predicted phases across 599 orbital windows. No qualifying later pulse appeared at any phase in these data. Both the actual eight-target and conservative ten-target adjusted ranks are one. A rank of one with no exposure is uninformative. [Phase windows and injections](windows.csv)
* Across all available follow-up targets 286 retrieved series yielded 126 usable quarters on 27 hosts. None of 412,976 later outside-transit measurements passed. These include archive files cached during other checks. The [early](early_files.csv) and [late](late_files.csv) manifests keep an explicit status for every quarter. Unavailable entries carry no evidence of absence.
* No pulse replaced the missing light in 7,925 early or 2,672 later central measurements. None passed at the opposite phase in 7,612 and 2,608 controls. The sample requires a recognizable transit to begin with. [Early coverage](early_coverage.csv) · [Later coverage](late_coverage.csv)

## Was there enough sensitivity?

At the nominated phases on other channels there were 564 clean slots for a single injected flash nearest a predicted center. With the brightest pixel subtracted and the flag forced on, 524 passed at 0.5% added light and all 564 at 2% and 10%. At Kepler-718 the counts were 160, 193 and 193 in 193 clean slots. Complete removal and single-pixel controls gave zero in these trials.

Over the four separate calibration phases, the particle model did give **one** pass in 38,307 opportunities at 0.5%. None repeated. All 108 covered schedules at each strength in the partial-removal model had enough hits before competition and rank cuts. For central replacements only 930/2,104 exposures and 15/24 covered schedules passed. [Sensitivity across phases](recovery.csv)

A real detector is under no obligation to split charge as assumed here. [Transferred corrections from other fields](pair.md#was-the-same-source-responsible) are a stronger control than a one-pixel particle. Visits on different channels change both the sensitivity and the available windows.

## Reproduce the largest sample

Run `python resume.py --full` here in the [project environment](../requirements.txt) to fetch or verify the files marked ok. Run `python scan.py`, `python decisions.py`, `python diagnostics.py`, then those three commands with `--late` added. Run `python windows.py` and `python verify.py`. The two diagnostic tables are written only for stages with matches. Re-running the unrestricted acquisition instead would change the coverage.
