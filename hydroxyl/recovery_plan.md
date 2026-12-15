# Sensitivity in real radio backgrounds

The orbit [coverage test](../bank/findings.md) measures geometric loss. Here we pay the full price of searching 594,169,411 correlated orbit and frequency pairs in measured noise. The test is separate from selecting and validating real peaks. No artificial signal enters any archived scan or the ranking of unmodified observations.

## Challenge

Use 12 batches of five simultaneous artificial lines. Place one in each of five disjoint sub-bands with nominal centers at −76, −38, 0, +38 and +76 kHz from 1665.5 MHz, jittered uniformly by ±3 kHz. Draw an independent circular orbit per line with the [existing velocity model](../velocities/model.py). Randomize the assignment of integrated powers 2, 4, 8, 16 and 32 within each batch. Units are the local channel scatter summed over the injected line in **each** native integration. A line swept over 100 channels can have peak power far below the stated value. Injection strength tracks local scatter, so this is a sensitivity experiment in noise units.

Add a uniform sweep convolved with a Gaussian of width 0.8 channel to **target power before normalization** in every integration, including the independent June target. Leave reference scans unmodified. Check that the added profiles are in bounds and separated. Use random seed 1665500 for placements, and 1665501 through 1665512 for velocity draws. Reuse the background across batches. Outcomes are correlated and only illustrate performance at this star in this band.

## Three comparisons

- Search every frequency of the nominal trajectory and apply the same five-peak selection as for the bank.
- Search all 59,411 orbits at all 10,001 frequencies with the actual discovery code. Keep only five peaks separated by at least 5 kHz. Each batch competes against its own background and other injections. Save the selected orbits and frequencies before scoring later scans.
- Evaluate the exact injected trajectory and frequency as a reference using the direct filter. This benchmark skips discovery. It retains the same validation thresholds as the blind search.

Match a selected peak to an artificial signal only if the predicted sweep captures at least half the injected energy on average over the 256 early target integrations. Compute geometric overlap of unit-area rectangles centered at the true and fitted midpoints, each at least one channel wide, before channel smoothing. Assign the highest-ranking matching prediction to each injection. Report selection and each validation stage separately. No retraining or recovery by refitting the later observations.

We will report the number of complete batches if runtime limits this challenge. No batch is stopped for a favorable or unfavorable result.
