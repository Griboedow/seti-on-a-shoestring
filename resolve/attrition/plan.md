# Do the surviving catalog projections stand out from other stars?

We know the [target results at every radius](../remnant/findings.md) and
the [earlier field rank](../../five/remnant/findings.md). We checked
Crossref for LHS 1817, NEOWISE profile fitting and pixel defects,
[VarWISE](https://doi.org/10.3847/1538-4365/ae562f),
[NEOWISE masks](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef),
[the previous selection](../../floor/methods.md) and the concurrent
[aperture test](../direct/plan.md). This retrospective check predicts
an unusually positive **profile-fit** projection after the same
detector exclusions on nearby stars. We inspected frame overlap only
for feasibility. Most stars use adjacent exposures of the same scans.

1. From the original [field](../../floor/controls.csv) take stars with
   catalog entries on ≥120 of the 289 scan IDs before quality cuts. Apply
   the [original unsaturated W2 selection](../../floor/measure.py)
   and restrict controls to the target scan IDs. Recover native W2 masks
   for all contributing frames there. Use AllWISE coordinates for field
   stars, the previous propagated position for the target. Drop scans
   missing any required mask, report completeness. Check the [target
   veto](../remnant/flags.py) using mask bits alone because intensity
   images outside the target frames are unavailable locally. Compare
   nearest pixel, 1, 1.5 and 2 pixel vetoes against no veto. Use any
   flagged pixel in any exposure to exclude a scan.
2. Apply the same [weighted shared-wave fit](../remnant/model.py) at the
   2010 phase to each star. Use catalog errors, a free visit constant
   and two common harmonics after dividing fluxes and errors by visit
   means. Require ≥100 scans before masking, ≥60 after, ≥14 visits
   with at least two retained scans each, ≥8 scans in each of four
   groups, full rank and condition ≤10 for the four weighted harmonic
   columns after removing visit constants. Freeze the same comparison
   stars across all radii. Report counts at each radius separately too.
3. Primary comparison uses 1.5 pixels. Call the projection unusual if
   positive and strictly higher than ≥95% of ≥20 common controls.
   Require the same at 2 pixels for stability. Report the rank of the
   decrease from no veto, the perpendicular sine, and a subset within
   0.3 mag of W2 = 7.8. Compare each control to the target refitted
   only on their intersection of retained scan IDs, with the same
   post-mask coverage rule. Report this paired fraction separately.
4. Inject a fixed 0, 0.6 or 1% orbital cosine and a 1% twice-orbital
   cosine into each control, proportional to its pre-mask visit mean.
   Refit after masking and compare to the remaining unmodified controls
   with the same percentile rule. Use leave-one-out ranks whenever at
   least 20 controls remain. These tests hold the noise and missing
   masks fixed. They cannot establish detector independence or a
   discovery probability.
