# A blackout in only one sum

See [motivation and target lists](intake.md). An archive interruption prevented the intended outside pilot. Before freezing these cuts we read only FITS headers, column names, times and cadence numbers on two early sector pairs. Both had low crowding fractions. We keep them for the instrument check.

## Alignment and flux

Group consecutive fast samples 6n through 6n+5 under slow cadence n. After removing TIMECORR, check that the six midpoints fall within 0.1 s of the expected offsets −50, −30, −10, +10, +30, +50 s. Require matching TIC, sector, camera, CCD and optimal pixel set. Require QUALITY zero and finite SAP_FLUX values in both products. Fast samples also require finite PDCSAP_FLUX, background and two moment centroids. Drop groups unless they and the four groups on each side are usable and consecutive. Require 500 remaining groups per sector. Normalize each flux series by its own positive median.

For each fast sample use the average of the medians of the previous and next six fast samples as its baseline. Define D as baseline minus fast SAP. Define P the same way on fast PDCSAP. On the slow grid compute

    L = 6 × slow SAP − sum of six fast SAP

and subtract the mean of the medians of L on the four preceding and four following groups. A deficit confined to one two-second read and entirely clipped from the slow image would give L ≈ D. A sustained deficit affecting all ten reads of that fast sample would give L ≈ 0. At low counts the darkest read can differ by pixel. The coadds have correlated photon noise and different ground corrections. We do not infer duration from L alone.

Use separate 1.4826 MAD scales about sector medians for D, P, L, background and both centroid residuals. Use fast baselines for the last three. Signed depths and ratios use local differences without further centering. Report failed sectors. Ignore coincidentally constant auxiliary channels when the residual is exactly zero.

## Frozen screen

1. Require D between 0.005 and 0.15, D ≥ 8 scales, P ≥ 6 scales and P/D between 0.5 and 2. Require no adjacent sample on either side with a positive SAP deficit larger than 0.35 D relative to the same baseline.
2. Require L ≥ 6 scales and L/D from 0.65 to 1.35. Reject a centroid or background residual greater than five scales in absolute value. Count common times before the last cuts. Veto an event if a second TIC in the same sector has a fast SAP deficit ≥ 6 scales within one fast cadence. Record the comparison coverage.
3. For each early target with CROWDSAP ≥ 0.5, forecast the D of the event with the largest smaller score of D and L, earliest on ties. In its later sector require another surviving deficit within 25% of the forecast, with CROWDSAP ≥ 0.5. Report changed detector and changed position separately. Inspect matched events for nearby quality issues and repeats in spacecraft cadence or adjacent stars. A photometric repeat would require independent follow-up. Run the sign reversal as an instrument comparison. Fast flares can be real.

## Efficiency

For each sector draw up to 256 valid fast slots uniformly without replacement, seeded by TIC and sector. Inject D of 0.005, 0.02, 0.05 and 0.10 into both normalized fast fluxes. Transfer fractions 0, 0.5 and 1 of that deficit into the slow average (change by fraction × D/6). Compare recovery by contrast, target group and sector, holding auxiliary channels, coincident stars, noise scales and reference levels fixed. Report two-sector sensitivity for the same isolated deficit in both sectors. These count conditional recoveries after calibration. They do not model clipping of individual noisy pixels or losses to time gaps. Check partial occultations in the presence of blending separately.
