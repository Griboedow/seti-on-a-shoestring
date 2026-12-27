# Does optical light change in step with the two September 2015 W2 scans?

The [timing check](plan.md) selected 63976a and 63980a solely by proximity.
I saw their infrared values during the frame audit. This is retrospective
for W2. The MEarth optical values have passed the previous pipeline's
quality cuts, but I have not examined the matched optical brightness.
[Winters et al.](https://arxiv.org/abs/2004.11225) describe the orbital
modulation. The [annual MEarth fits](../../redlight/findings.md) and
[infrared phase analysis](../../floor/findings.md) do not compare this
particular pair of epochs.

For a change lasting through the offsets between exposures, predict the
same direction in both optical telescopes as in W2. Use **all** accepted
[MEarth DR11](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt)
measurements within ±15 min of each infrared midpoint. Compare median
differential magnitudes for the later and earlier sets per telescope.
Report the fractional flux change and check survey-corrected magnitudes
and the nearest single measurement per telescope. Flag any change of
meridian side, segment or instrument version. Do not extrapolate to the
infrared timestamps.

Report W2 change and its formal error from [scan weights](../../floor/target.csv).
A common sign is only descriptive. Require a W2 difference exceeding
twice its formal uncertainty, both telescopes agreeing in sign in both
reductions, unchanged configuration and a larger absolute W2 change than
95% of at least 20 other accepted NEOWISE pairs at the same time spacing
(±15 min, exclude the selected UTC date) for a follow-up flag. Pairs
share visits and telescope measurements share observing conditions.
No inference of causation or a repeatable correlation from one night.
