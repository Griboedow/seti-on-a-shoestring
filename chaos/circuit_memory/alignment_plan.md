# Follow-up on a different physical observable and untouched files

The [first test](protocol.md) failed on R70 settings 34–38. Its triplet
readers scored 35 and 39 of 80, and the distant checks used settings 21
and 51. A stable nonzero phase difference can give a large pairwise locking
magnitude even when the fields point in different directions. In the first
calibration sweep even setting 1 had a median over 0.93.

[Leyva et al., Eq. 4 and Fig. 4](https://arxiv.org/abs/1203.6508) used
the magnitude of the instantaneous mean phasor, averaged in time.
Their experimental phases come from crossings. Using analytic phases
from the same blocks as the initial study, I inspected **experiment 2**
at the original coarse positions, including all six columns. On 70 kΩ
settings 41, 46 and 51 the six-channel medians were approximately
0.26/0.87, 0.23/0.89 and 0.21/0.89 (increasing/decreasing). At 36 and
56 the medians nearly matched. All three central settings also separated
the two training triplets. This informs the new choice of setting and
observable. The prior negative comparison stands.

**New prediction.** At the middle of this candidate interval, simultaneous
phase alignment from just three channels should transfer across sweeps
and to the other three channels. A reader retaining only the phase and
frequency of one pure tone per channel might already suffice.

* Fix target settings 44–48, distant checks 31 and 61. The corresponding
  experiment 3 files for both resistances have not been opened. These
  are new settings within an already sampled sweep, not a new experiment.
  Keep all original pairing, prefix, block, offset and scoring conventions.
  Do not extend or relocate the target.
* In each triplet take the temporal mean of the magnitude of the simultaneous
  mean of three unit analytic phasors. Use the same Hilbert transform and
  64-row edge trim. For the ordinary periodic alternative synthesize one
  unit cosine per channel at its own strongest non-DC Hann-windowed bin,
  with that bin's measured phase. Use the same alignment statistic. This
  isolates what survives keeping only one Fourier coefficient. It cannot
  show whether an externally driven periodic circuit can store the state.
  Retain the original phase-lock, single-site mean, scale and bin controls,
  now trained at the same five new settings.
* Freeze each threshold from experiment 2 columns 1–3, separately at
  70 and 55 kΩ, using the original midpoint rule. Test on experiment 3
  columns 1–3 and 4–6 without refitting. Also apply the 70 kΩ threshold to
  the 55 kΩ recordings. Retain the initial gates of 0.80 overall for
  both target triplets, 0.75 on four of five steps in each, at most
  0.65 for the two pooled distant steps and each 55 kΩ control, and
  0.75 on inner steps 45–47 for each ±1 descending-file shift.
  Require a separate 0.10 margin over the strongest individual site
  and a separate 0.10 over the phase-preserving cosine reconstruction
  for added predictive value. Report the single-site and periodic
  comparisons regardless of outcome.
* Verify that no selected file prefixes duplicate one another. Keep the
  sweep, drift and documentation limitations from the initial test.
  Calibration using all six channels informed which steps to request.
  The second triplet is disjoint for threshold fitting and evaluation,
  but its calibration behavior was visible during follow-up design.
