# Both ends of the charge trail dimmed at 26 of 28 HD 139139 events

A change confined to one end of the saturated column would have difficulty explaining the paired losses in the tested scenarios. **The formal sensitivity requirement failed.** Only 127 of 256 injected schedules with equal losses at both ends passed, below the required 80%. A shared detector effect remains possible.

![Losses at each end in all 28 windows and the fraction with both signs positive on shifted schedules](ends.png)

## Which events carried the result?

The [earlier study](../../five/irregular/findings.md) found an aggregate deficit near the ends of the charge trail. Before measuring the [individual events](events.csv), we [fixed the split](plan.md) below row 229 and above row 231 of column 550. We removed time, pointing and image-shape trends separately at each end using normalized pixels outside the column. A positive coefficient means missing light in units of the published depth, with no correction for signal lost to detrending.

Both ends were positive except at events 8 and 16, in calibrated and raw counts alike. Each estimate uses a different set of pixels. They share the original event selection, instrument and nuisance terms. A positive sign by itself does not establish a detection at one end.

| Mean loss over qualifying events | Lower rows | Upper rows |
|---|---:|---:|
| All 28, calibrated | 0.339 | 0.244 |
| Smallest mean after dropping any one event | 0.327 | 0.238 |
| After removing each side's three largest terms | 0.302 | 0.225 |
| Raw counts, including detector offsets | 0.121 | 0.087 |

Both means and the paired fraction ranked first in [257 placements](shifts.csv), including the observation. The closest competing paired fraction was 25/27 one cadence away. These shifts overlap. Their ranks cannot measure the probability of a detector fault.

## Can selection on summed light create the pairing?

The [discovery](https://arxiv.org/abs/1906.11268) used the total light. We therefore [planned a second check](selection_plan.md) after seeing the paired result. It excludes shifted events touching the original boxes or a two-cadence buffer. We imposed losses totaling 70% of each nominal depth, projected the full image and both ends, and selected on the measured full-image deficit.

| [Model](selection.csv) | Both positive after requiring half depth | Mean paired fraction at matched total depth |
|---|---:|---:|
| Observed | 25/26 | 24/25 = 96% |
| Lower end only | 1,589/3,435 | 48.7% |
| Upper end only | 1,629/3,435 | 52.4% |
| Equal split | 3,137/3,435 | 91.8% |
| Unmodified shifts | 14/22 | Insufficient coverage |

We matched each event to its own placements within 0.10 of the observed coefficient. The three injections reached ten matches for the same 25 events. Only one event met that condition without injection. The percentages weight each event equally. This diagnostic favors a shared loss over either one-sided example. It cannot reproduce the original search or distinguish an astronomical eclipse from missing charge before it spreads.

## What limits the comparison?

In the [original schedule test](summary.csv), lower-only and upper-only injections each passed once in 256 placements. Both successes were one cadence from the real signal. The equal-split recovery shortfall stands. None of eight usable planetary comparison campaigns passed all criteria, even though several showed paired losses in every transit. Kepler-410 A quarter 8 had only three usable transits and was excluded. Of the eight, four met the sensitivity requirement. The strict rank cut for the paired fraction has limited resolution with few transits.

## Reproduce

Use the [project environment](../../requirements.txt) and the [earlier input files](../../five/irregular/findings.md#reproduce). If uncached, first run `python fetch.py` and `python controls.py --fetch` in `five/irregular`. Here run `python paired.py`, `python selection.py`, `python check.py` and `python plot.py`. The latter two work from the saved tables. In shifts.csv, −1 indicates a placement excluded from injections.

[Two targets](../README.md) · [Earlier checks](../../five/README.md)
