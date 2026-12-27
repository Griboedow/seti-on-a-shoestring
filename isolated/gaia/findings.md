# Can catalog rejection counts predict a one-off dip?

**Twelve stars had one rejected loss with support in all three Gaia bands. None fell in the first 19 TESS sectors.** A date audit exposed one more observation opportunity during [sector 20](../january/findings.md). We kept it separate because we extended the time window after seeing the dates.

![Dates and depths of the twelve selected Gaia events against the TESS observing interval](dates.png)

## From a catalog to the actual observations

The [planned selection](plan.md) returned [19,044 static entries](catalog.csv.gz). Of these, 11,856 met the additional quality and variability cuts. We took [72 per cell](sample.csv.gz) across 34 cells, ranking before retrieving epochs. All 2,448 stars were recovered, comprising 2,414 NON_VARIABLE and 34 POSSIBLE. These labels permit undetected eclipses.

A total of 234,322 [visits](epochs.csv.gz) came from [102 batches](batches.csv), 11 from ESA DataLink and 91 from the ESA Parquet release. We compared [23,466 visits to 264 stars in both formats](overlap.csv). Source IDs, transit IDs, counts, flags and fluxes at stored precision agree. The largest time difference is below 0.00000004 s. This checks the [retrieval change](retrieval.md). Both copies come from Gaia.

| Selection | NON_VARIABLE | POSSIBLE |
|---|---:|---:|
| Enough usable visits | 2,412 | 34 |
| Visits with at least seven G outlier bits in those stars | 59 | 6 |
| Stars with exactly one qualifying G drop | 19 | 2 |
| Also down in BP and RP | 11 | 1 |
| Opposite-sign G controls | 9 | 0 |

Only 56 stars had the required concentration of G outliers in a single eligible visit. Counts in the catalog do not say how many detectors were flagged together. One of the twelve color-supported events, 4678637931439143040, has problematic color flags. We retained it as specified.

The [injections](trials.csv) illustrate this restriction. At one randomly drawn eligible visit for each of 2,446 stars, none of the times happened to have enough simultaneous outlier flags. Even a 20% simulated loss could not pass. When we drew one already rejected visit for each of the 56 stars, 12 passed unmodified and 24 passed after a 20% injection. This preserves existing flags without rerunning Gaia's pipeline. It cannot measure how often a new physical event would be rejected by that pipeline.

## When could TESS answer?

Ten of the twelve events occurred before sector 1. One was in the gap between sectors 9 and 10 on 26 March 2019. The last, 2 January 2020, fell beyond the specified cutoff. Absence of coverage leaves the events untested. The one G-only event and three weaker [comparison events](validation.md) that landed on silicon cannot be promoted into the primary sample.

[Counts](counts.csv) · [Triggers and controls](triggers.csv) · [Geometry](coverage.csv) · [Four predicted controls](ranked.csv) · [Reproduction](../sky/methods.md)

## What did the comparison stars do?

The G-only loss has extra flags that interrupt a clean seven-detector sequence. The three weaker comparisons have seven-detector margins of 0.23–0.90% under the original error rule. One other star dimmed among 51 near the G-only observation. None of the four fields meets the shared-loss veto. The [cross-identifications](../sky/names.csv) include a Gaia DR3 match for each source and no VSX entry within 35″.

TESS had a usable center at all four times. No central exposure or usable one-day control passed both measurements. One of the eight shifted windows lacked coverage. At the observed depths, full-exposure injections passed in two of four central images and three of seven controls. No 300-second injection passed. The test has limited power for short events. In the [separate sector 20 check](../january/findings.md) an hours-long eclipse showed how even a deep drop can be lost when the reference images also fall in eclipse.

[Detector samples](series.csv.gz) · [Detector bounds](detector.csv) · [Field counts](field.csv) · [TESS images](frames.npz) · [Scores](scores.csv) · [Duration sensitivity](duration.csv) · [Overview](../README.md)
