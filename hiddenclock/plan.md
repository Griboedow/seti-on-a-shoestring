# A clock made entirely of discarded charge

A narrow beam could sweep the line of sight every few days but emit only on some sweeps. If the detector pipeline removes practically all of a brief exposure, *a clean stellar light curve could be the wrong place to search*. The [previous image test](../dropped/findings.md) missed every fully subtracted injection by construction. Here we reverse that selection. Look for an unknown stable period in events with a quiet corrected star and charge on its image. Require a time prediction on another year, regardless of which planet happens to transit. The clock search itself is conventional. Its input, independent prediction and sensitivity to complete removal are the point of the experiment.

We searched the project, the cached OpenAlex and Crossref literature search for optical SETI, fast flashes, Kepler flagged events and flares, [the archive manual §2.3.2](https://archive.stsci.edu/kepler/manuals/archive_manual.pdf) and [Davenport §3.1](https://arxiv.org/abs/1607.03494). That study dropped particle flags. [A dedicated flash search](https://doi.org/10.3847/2041-8205/818/2/l33) used a different receiver. [Previous clock work](../chaos/arrival_gate/README.md) considers arrival gating in retained light curves. [Earlier off-aperture checks](../offaxis/plan.md) discarded the star itself. Do not treat this as a comprehensive priority search while some archives are inaccessible.

## Sample and event definition

Use the [fixed 420 admitted Q2–9 stamps](../offaxis/fields.csv) from the Kepler checkpoint. The same data have been used for template and off-axis screens, including summary counts in later quarters. We have not extracted this event series, selected its period or inspected its timing predictions. This is a retrospective split, not a new observing run. Use Q2–5 for all period choices and Q6–9 for transfer. Do not open the new second-half event table until the forecast file is committed.

Require four optimal pixels, crowding fraction ≥0.8, valid exposures with at least three usable neighbors out of four on each side, quality bits 16, 128 and 2048 allowed, and at least 500 outside-transit cadences as in [the earlier pixel method](../dropped/plan.md). Do not require a transit template. Use the per-pixel median flux clipped to nonnegative as an empirical footprint. Use exactly the earlier per-pixel noise scale. Project the corrected difference and the restored difference onto the same whitened footprint. Keep a cadence with bit 128 only if

* the corrected projection has absolute value ≤3,
* the restored projection is ≥8 and its cosine with the footprint is ≥0.80,
* the summed positive removed charge is nonzero.

This region is disjoint from the four earlier on-target hits. Even a single-pixel hit may qualify on a sharply peaked star. Particle showers, sensor effects, flares, detector periodicities and interruptions can all mimic this signal.

## Find one clock on each star

Use barycentric times in BKJD and a common epoch of 100. Search 0.75–12 d in log steps of one long cadence divided by 3,200 days. This limits the accumulated spacing error to about a quarter cadence over 800 days. For each period use the densest moving window of full width **1.5 long cadences** in folded time, including windows crossing phase zero. For ties use the smallest occupied start phase. Record the midpoint of the extreme events in that winning window.

Let n be the number of early events, m the largest count in the window and p the width divided by period. Rank by the binomial log likelihood gain

    m log[m/(np)] + (n−m) log[(n−m)/(n(1−p))]

if m/n > p, otherwise zero. Use zero for 0 log 0. Break ties in favor of shorter periods. This is a ranking score, **not** a significance. Allow at most one clock per field. Require at least six hits on distinct cycles and at least two channels in its window. Do not move to a runner-up if these fail.

## Transfer

Require at least five distinct later cycles on at least two channels within one long cadence either side of the prediction. Count no more than one vote per cycle. For qualifying predictions, compare the later count to 19,999 controls shifting the clock origin independently in each later quarter by a uniform fraction of a cycle. Count ties and the original. Multiply the rank by all stars searched with any usable early record and require ≤0.025. These rotations condition on the measured events. Strong gaps or similar phase dependence of selection violate exchangeability. A pass requires inspection of other stars at those times, a spacecraft-time check, and independent observations.

## Can this receiver recover a sparse signal?

Insert one fixed train at a time into eligible exposures of each field with at least two channels per half. For each of 16 trials draw period log-uniformly over the search range and origin uniformly over the cycle. Use one visit per cycle, choosing the nearest usable cadence within half an exposure. Emit independently with probability 0.10 or 0.30. Add either 0.5% or 2% of the usual stellar light, shaped like the empirical footprint, to the removed image alone and force bit 128. Keep noise, neighboring medians and gaps fixed. Run the entire period search on the combined event list, including competition from real hits. Report recovery of the actual period to within one cadence of drift in 800 days, transfer with the multiplicity penalty and correct later phase. Aliases do not count as correct periods.

As a practical control repeat the 2%, 30% case with 25% of the signal left in the corrected pixels. For a null check scramble the recorded events among usable times in the same quarter, independently 16 times per star, then repeat selection and transfer. Use deterministic independent random streams. This is a study of the retained timing information. It cannot determine the probability of removal by the Kepler pipeline.
