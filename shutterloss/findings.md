# Did TESS lose a brief blackout in just one sum?

**No isolated dimming met the discrepancy test in 10,001,760 fast measurements.** We compared averages made from the same arriving photons. A very brief blackout might mostly disappear from the two-minute sum because of onboard rejection of the lowest and highest reads. We looked for a significant deficit in one 20 s sample that was largely missing from the simultaneous two-minute product. [Motivation](intake.md) · [Frozen tests](plan.md)

## Coverage and losses

The 240-star list was fixed before acquisition. Archive outages left **212** early pairs and **134** later pairs of products, of which 211 and 132 passed the aperture and coverage checks. There were 131 targets with two usable visits. The later set prioritizes bright targets within the incomplete fourth group. The [five cohorts](cohorts.csv) count the pilot stars only once. The last group has no later products here.

| Stage and observing program | Usable stars | 20 s samples | Isolated optical dips | Missing also from the 120 s sum |
|---|---:|---:|---:|---:|
| Early bright stars | 93 | 1,722,906 | 0 | 0 |
| Early white dwarf program | 118 | 3,225,894 | 0 | 0 |
| Later bright stars | 75 | 2,446,878 | 12 | 0 |
| Later white dwarf program | 57 | 2,606,082 | 0 | 0 |

No early prediction survived to test recurrence. The sign-reversed control gave five isolated optical brightenings across both stages and no passing coadd difference. Simultaneous controls in the primary search were limited to the same cohort and sector. In 31 usable star visits the cohort had no other star in the sector. This limitation was not decisive since none passed before the comparison veto. [Survey](survey.csv) · [Seventeen rejected cases](rejected.csv)

## Would real dimmings be missed?

The white dwarf program supplied many compact targets but very little sensitivity. In **108 of the first 118** usable light curves, eight noise scales exceeded the allowed 15% depth ceiling. These are program labels, not independent stellar classifications.

We inserted a deficit into an otherwise usable fast exposure and let a specified fraction survive into the simultaneous slow sum. Under complete clipping in the slow sum, requiring consistency in two visits recovered **12,922/19,200** trials of a 2% dip for 75 bright targets, versus **0/7,168** for 28 white dwarf program targets passing the crowding cut. At 10% these became 18,668 and 227. Letting half the 2% deficit through left only 25 successes on the bright sample. [Efficiency](efficiency.csv)

This is conditional on the processing assumptions. The times were drawn independently in each visit and the paired trials compare matched indices. The simulation does not estimate how often a physical signal gets clipped, or account for changed quality flags. Even total extinction for 2 s gives at most a 10% deficit averaged over 20 s for a constant source. [Duration ambiguity and photon simulation](duration.md)

## Two stars, opposite excursions

All 12 isolated optical dips belonged to **TIC 64836837** in sector 83. For two of them **TIC 331034236** brightened in the very same exposure. They were in different analysis cohorts on the same CCD over 1,400 pixels apart. At both events the background or centroid checks were also abnormal. The apparent coincidences invited a direct [prediction from other detectors](pointing.md). These are selected examples and the two events were known before fitting the model.

We used the measured motion of nine bright stars on **three other CCDs** on camera 3. Their two leading motion components accounted for 80.2% of the training variation. A linear fit learned each target's response outside the entire event interval and a further 12 hours on either side. The fits used neither target's flux as a predictor. The table gives changes in flux, so a dip has a negative sign.

| Fast cadence | TIC 64836837, measured | Predicted | TIC 331034236, measured | Predicted |
|---|---:|---:|---:|---:|
| 10123685 | −2.97% | −2.34% | +2.57% | +2.26% |
| 10126981 | −3.18% | −2.02% | +3.07% | +1.97% |

All four signs and half-amplitude requirements passed. Of 12 dips, 11 had comparison coverage and the model predicted all 11 signs. The RMS error fell from **2.83% to 0.99%**. The first target's 12 largest independent predictions outside the selected events also got all signs right. The zero shift gave the lowest error among 9,062 cyclic alignments at the covered dips. The ranking is conditional on the selection, gaps and timing. [Records](motion_coverage.csv) · [Other predictions](motion_trials.csv) · [Shift checks](motion.csv)

![Cross-detector predictions give opposite flux changes at the two simultaneous exposures.](motion.png)

Common pointing or another correlated change in the images is a plausible explanation. Two stars need not change their luminosities in opposite directions to produce this pattern. The mechanism behind the motion is not determined.

## Reproduce

From this directory use the [project environment](../requirements.txt). For N = 1 to 5 run `python batch.py batchN --restore` with the digit substituted. Then run `python batch.py batchN --late --restore` for N = 1 to 4. Restoration checks each pair's hashes. The fourth follow-up includes all available complete cached pairs at the cutoff. The [cohort plan](batches.md) describes the early boundaries. With the cache present the restore flag can be omitted. Run `python survey.py`, `python verify.py`, `python rejected.py`, `python pointing.py` and `python show_motion.py`.
