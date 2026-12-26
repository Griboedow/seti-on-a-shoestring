# Two tests in the removed light

The [intake](intake.md) fixed the targets, rationale and archive split. We inspected the unrelated Kepler-27 pilot and file metadata only. Both questions use the same predicted shape, the **image of the light blocked by a planet**, learned from the other orbits. A nearby unresolved source, ordinary flare or activity correlated with orbital phase can also satisfy the shape test. A particle that deposits charge in several pixels could pass by accident.

## Difference images

Use DR25 long cadences. Allow only quality bits 16, 128 and 2048. Require good times and finite fluxes and uncertainties in all optimal pixels. Use FLUX for the baseline, FLUX plus the archived COSMIC_RAYS values (missing means zero) for the observation. This approximately reverses one pipeline stage. Require an optimal aperture of at least four pixels and CROWDSAP ≥0.8.

Fold each host at its selected catalog ephemeris. In each complete neighborhood take a baseline from the median on each side and average the two. For central transits use phase distances 0.8–1.6 transit durations on either side of the midpoint, at least two measurements on each. For points more than one duration from mid-transit use the previous and next four exposures, with at least three valid on each side, all baseline points farther than 0.7 durations from mid-transit. Use a robust per-pixel noise scale from these latter differences, no smaller than each pixel's typical FLUX_ERR. Require 500 such exposures per quarter.

For each transit take the out-of-transit level minus the mean **corrected** image within 0.20 durations of the midpoint. Take median transit images separately for even and odd orbit numbers within each quarter. Require at least three transit images in each group, cosine similarity ≥0.80 and positive total deficit at least five times the quadrature sum of pixel noise in each group. Use the other parity's template to measure each exposure. Clip negative template pixels to zero. This selects strong, stable and measurable transits. The inferred depth is specific to the aperture.

## Pulse image and independent pixels

For a candidate exposure use its restored image minus the local baseline outside transit. Inside, add back one transit template. Whiten both image and template by the noise scales, project the image onto the unit template and convert the result back to multiples of the template. Require all of the following.

* Quality includes 128. Split pixels into those with positive removed charge and unaffected pixels. Each side must have at least 10% of the squared whitened template norm. The removed charge alone must contribute at least 25% of the full signed projection.
* Total projection ≥8 noise scales. Separate projections on both sides must be ≥3, with fitted amplitudes agreeing within a factor two. Cosine of image and template must be ≥0.90. This rejects single-pixel hits at the cost of missing fully corrected flashes. Report the stages and the effect of using the corrected flux alone. The projected scores are diagnostics in correlated noise.
* Check the raw counts of any later repeat against a local baseline, with the same timing windows and common offset removed. A repeat also needs a positive raw contrast. Test sensitivity to individual bright pixels and a shared detector time. A single event earns no claim.

## 1. Orbit-locked flash outside transit

A directed short pulse can be much briefer than a 29.4 minute exposure. For each host select its strongest qualifying event in Q2–9 by the **smaller** of the two projections, earliest on ties. Order these nominations by score then KIC and freeze at most ten. Require **two** later qualifying events on separate orbits, each on a detector channel different from the discovery image, within 1.5 long cadences in wrapped orbital time. A phase-shift comparison will rotate the forecast through 9,999 equally spaced nonzero fractions of the orbit. Score by the second-highest weaker projection, zero when missing. Count ties and the true prediction, multiply rank by the number of frozen targets and require ≤0.025. Phase-dependent variability, gaps and timing variations can bias this comparison.

## 2. Intermittent compensation of a blocked star

At one exposure per transit nearest mid-transit (within 0.20 durations), a short pulse might supply exactly the missing light. Require a qualifying restored amplitude from 0.75 to 1.25 transit depths. The corrected image must show at least half the usual deficit. For the control, use one out-of-transit exposure per orbit nearest phase 0.5 within 0.20 durations. There look for an equally strong positive pulse after the same quality and shape cuts, requiring corrected amplitude at most 0.5 depth. The control checks the pulse size and image, but can differ in noise and sampling. Require two central matches in each time half, none at the opposite phase, and at least two detector channels overall. Freeze all early nominees. Treat this as a descriptive screen. A steady cloak would have erased the template.

## Sensitivity

Insert artificial flashes into clean measured backgrounds before looking at later outcomes. Use the median normalized optimal pixel light outside transit as an approximate source image, independent of the transit difference fit. Model an ideal subtraction of the brightest pixel only. Add charge to the remaining pixels and assign the removed amount to the core. Force bit 128 and leave noise, eligibility and transit templates fixed. Test 0.5%, 2% and 10% of the stellar light outside transit, and one measured transit depth at the center. Repeat with the same total charge **only** on the brightest pixel as a particle control. Test a rotating opportunity once per orbit at four deterministic outside phases, and central compensation on one transit in five, fixed by orbit number. Compare recovery of single exposures and recurrent patterns on distinct channels before phase-rank and competition cuts. Also count template exclusion and full-subtraction losses. A real cleaning algorithm could subtract all, none or different fractions of these pixels. These trials cannot measure its probability of doing so.
