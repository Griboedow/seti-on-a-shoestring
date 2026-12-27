# Does an irregular train repeat behind the TESS dip?

[Rappaport et al.](https://arxiv.org/abs/1906.11268) give the 28 K2 events in 2017.
[Alonso et al.](https://arxiv.org/abs/2310.10332) searched 2021–22 CHEOPS.
[The Mysteries Department](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put)
already tested detection of *individual* dips in 2025 TESS S91 and flagged
a marginal 2.2 h event at BTJD 3778.5485. The [MAST footprint](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=234.27555&dec=-19.143)
returned only S91. These epochs do not overlap. The repository has tested
[K2 timing structure](../../randomclock/findings.md) and [K2 readout](../../smear/findings.md).
I know the published candidate time and results. I have checked the archive
headers but have not inspected the TESS fluxes.

New conditional prediction: if the TESS feature marks the return of a
long-period occulting complex with stable projected spacings and speed,
**other** dips should repeat at the same time offsets. Test every
identification of the TESS feature with a [K2 event](../../smear/events.csv)
without shifting or stretching the train. This restrictive hypothesis
does not cover independent random occurrences, orbital evolution or
generic recurrence. The anchor was selected in these data.

* Use finite quality-zero QLP S91 TIC 70652803 detrended flux, scaled to
  ppm by its median. Repeat with SAP as a processing check. These share
  photons. Always hide ±0.15 d about the reported feature and similarly
  mask each trial anchor. Use no other clipping.
* Measure each other event as a box of its tabulated duration. Interpolate
  the two flanking means linearly to the mean in-box time. Flanks extend
  from 0.75 to 1.75 durations on either side. Omit other predicted boxes
  from the flanks. Require at least half the nominal 200 s samples in each
  of the three intervals. Score an identification by the median measured
  to predicted depth ratio across at least **four** usable companions.
* Compare the best of 28 at the real time with the same search at 512
  equally spaced indices among good timestamps outside the masked interval.
  Flag only if the maximum exceeds both 0.5 and the 99th percentile of
  control maxima. Repeat with reversed signs. These correlated placements
  give a descriptive benchmark, not a discovery probability.
* At each eligible identification, add the predicted companion boxes to
  the real background with depths 0, 1, 2 and 5 times K2 in observed ppm
  and fractional exposure overlap. Report how often the injected
  identification itself clears the fixed search threshold at the real
  and control placements. Check the original anchor depth separately with
  the same local box rule and no anchor mask. No claim about its origin.
