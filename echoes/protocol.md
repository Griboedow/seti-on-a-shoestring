# Fixed-delay flare echo test

This is an exploratory archive analysis. This file records the design before measuring the stacked delay curves and reading the held-out results. It is not an external preregistration.

## The prediction

An optical repeater, or a reflector whose projected path length is stable, can copy each impulsive stellar flare after the same time delay. We test for a positive replica of each flare's **own short waveform** at a fixed lag in later observations. No periodic trigger or cooperation between stars is required. The model excludes most ordinary moving reflectors and variable processing delays.

## Sample and time split

Use Galletta et al. (2025) stars with at least 50 reported flares across TESS sectors 1–26 and any coverage in 27–76. Ignore published late flare counts. Keep only the more active early target in each group closer than 60 arcsec because the apertures overlap. For each half take at most six evenly spaced available sectors, including the first and last. Use 120-second TESS SPOC photometry, unflagged data only. Require at least eight clean primary events on at least five distinct observing days in both halves for validation.

## Detection and inference

1. Detect impulsive bright peaks in PDC-SAP using robust first-difference noise. Require an increase of at least eight noise units relative to the preceding baseline, a rapid rise of at least five units, a sustained positive neighbor and a significant positive departure from local quadratic curvature. Check the same primary in SAP. Keep only the first accepted event in 130 minutes, without cutting on the presence of secondary pulses. Require complete sampling over ±128 minutes.
2. Remove a quadratic trend from the nine samples centered on each primary. Correlate that unit-norm waveform with the nine-point windows centered at 20, 22, …, 120 minutes after the peak. Normalize by the per-sector noise, cap individual responses at ±4, and give stronger sharp pulses moderately more weight, capped at 2.5. Subtract each event's mean over each of three contiguous 17-position delay bands.
3. Group events by sector and integer BTJD day. At each lag divide the sum by the square root of the sum of daily mean-square contributions in that lag band. Choose the largest early score separately for each target, then freeze the lag. Measurement availability may restrict the validation sample. No late amplitude enters lag selection.
4. Only the held-out, positive, fixed-lag test is primary. Compare each late score to 19,999 random rotations within its band, using the same rotation for events on the same day. Multiply the upper-tail p-value by 25 to cover all selected fields. Require adjusted p < 0.05. This null treats the 17 positions as exchangeable under cyclic shifts and preserves much of the observed correlation structure. Stellar physics can still violate it.
5. Inspect time-reversed control lags, other aperture data, background, centroid, strongest-event sensitivity, repeated secondary structure, and independent follow-up where available. These are exploratory diagnostics. Test recovery of injected copies through the lag search and validation in real, already selected flare windows. Report limits of the temporal resolution and selection.
