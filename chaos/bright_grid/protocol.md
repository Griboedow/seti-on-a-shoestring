# A phase grid on bright, simultaneous Nançay samples

## Prediction and scope

The [earlier angular test](../sector_sky/README.md) recovered all 24
ideal FRB replays at each of 2, 4 and 8 sectors but none at any of the
three orders when the actual angular residuals were retained. It used
all samples equally, including weak radiation. The [peak test](../source_phase/README.md)
used selected short peaks with local references and the [lag study](../repeat_sky/README.md)
showed how smooth angles can imitate repetition. Neither tested the
doubling relation using measured polarized strength while preserving
every missing time step.

[Hewitt et al.](https://arxiv.org/abs/2308.12118) found bright, nearly
linearly polarized emission and changing position angles. For well-measured
P = Q+iU and independent isotropic component noise with SD σ, the linearized
uncertainty of arg(P) is σ/|P|. This motivates inverse variance weights.
At low signal the amplitude is biased and angle errors are non-Gaussian
([Montier et al.](https://www.aanda.org/articles/aa/pdf/2015/02/aa22271-13.pdf)).
[Polarized shot noise](https://arxiv.org/abs/2601.19254), a changing
source angle, residual calibration and frequency-dependent structure
can all matter even in bright bins. Only twice the polarization angle
survives in arg(P). The electric-field phase is unavailable.

**Prediction before weighted scores or coverage.** Favoring simultaneous
bright samples should recover the two-sector rule on ≥20/24 full-angle
replays across all three bursts and outperform the equal-weight version
with the same split. Higher orders should be less tolerant. Independently
check whether the unaltered measurements support the same changing sectors
under the rules below. This is a new receiver on previously studied data.

## Exposure, locked without using angles

Use [the existing paired NRT sums](../repeat_sky/linear.npz), calibrated
from [Hewitt et al.'s release](https://doi.org/10.5281/zenodo.10552561).
B1, B2, B3 each have 1,875 consecutive 16 µs cells in each of two
interleaved sets of clean frequency channels, plus the same length of
displaced background. Use the same time origin, windows and masks as
[the original reduction](../repeat_sky/protocol.md). No clock search,
interpolation, temporal rebinning or concatenation.

* For each burst and band use σ = sqrt(mean(|P_off|²)/2) in the displaced
  window. At the original time t put r(t) = min over the two bands of
  |P(t)|/σ. Use w(t) = min(1,(r/20)²) if r ≥ 5, otherwise zero. The floor
  excludes weak simultaneous measurements, and the cap limits the influence
  of one extreme peak. These are engineering choices. An individual
  product at distance d gets the **minimum** w from t to t+d inclusive.
  For d=2 this includes the intermediate cell. A gap never becomes an
  observation or a shortcut. Keep each trajectory running on the full
  time axis even during a dropout.
* Use the earliest prefix containing ≥40% of the total three-cell weight,
  ending just after the last contributing triple. If no such products
  exist, use 750 bins and fail coverage. Freeze this cut using amplitudes
  alone for the burst. Use the remainder as one held-out interval. Drop
  products crossing the cut. For each half and for d=0,1,2 require
  (sum w_d)²/sum(w_d²) ≥32. Report active counts, effective counts, run
  lengths and cuts. Effective counts describe weight concentration. The
  products overlap, so they cannot be treated as independent.
* Apply the frozen sky weights and split to the matched blank at identical
  relative indices. This avoids an empty comparison selected for brightness
  in receiver noise. For the reverse control reverse both samples and
  weights and recompute the 40% cut. A comparison that lacks coverage
  cannot establish a passing pattern. Use the same rules in replays.

## Angle and label tests

For each M=2 through 16 and each band use z(t)=exp(i M θ(t)). Take all
averages below with the corresponding d weights within the given interval.
The axis φ is the argument of the first interval's average z(t)² conj z(t+1).
In *each* interval require real projections of the one-step mean on φ
and the z(t)⁴ conj z(t+2) mean on 3φ of at least 0.35 and 0.18.
For nonconcentration require |mean z^j| ≤ max(0.25,2.3/sqrt(N_eff,0))
for j=1,2,4. The finite-exposure allowance applies only to short effective
samples. It is a dispersion check, not a significance threshold.

In B1 choose the smallest M passing the initial angular checks in both
bands with initial coverage. No fallback. Use this same order for all
intervals of all bursts, estimating only the two axes and one cyclic
label offset anew on each burst's initial interval. Compare labels
floor((Mθ−φ)/(2π)) modulo M. Choose the most frequent difference between
the two labels on that interval using w, smallest on ties. In held-out
data require weighted agreement ≥0.70 after this shift, agreement at least
0.15 above the dot product of the two weighted label histograms, and
largest marginal bin ≤0.75. Require coverage, angles and labels in all
bursts. Veto if either matched blanks or reversed measurements also pass
all bursts at the same order. No probability of discovery is assigned.

## Sensitivity, confounds and scope of labels

Reproduce the NRT trials from [the earlier generator](../sector_sky/experiment.py),
including its 24 PCG64 trajectories at each M=2,4,8 with seeds
[40219,1,M,burst_index] and 52-bit fractional windows. Score the same
unknown-order selection and complete vetoes for each case.

1. Ideal signals use a common doubling state, random shared labels,
   arbitrary per-band origins and independent 1° Gaussian angular errors.
   Repeat with a quarter and with the full wrapped measured residual about
   each band's original complex sum. The latter is exactly a rotation of
   all measured polarized emission and noise. These changes leave the
   weights invariant.
2. As a separate instrument check, put the ideal noiseless direction on
   sqrt(max(0, |P|²−2σ²)) and add the actual matched complex off-burst
   samples, without another angular perturbation. Use the original weights,
   known by construction. This optimistic comparison removes the sky's
   original direction and does not model self-noise. Its weights would
   need a separate amplitude estimate in operation.
3. At 1° also test one occupied sector, unrelated labels between bands,
   shared labels with independent uniform fractional samples, and the same
   deterministic repeating 31-step fraction table with a sector counter
   as before. Require ≤1/24 acceptances at any order in each of the first
   three controls. Report the counter as a deliberate ordinary imitation.
4. To separate other changes to the earlier receiver, compare the full
   measured residual replays under two additional weighting choices with
   the **same frozen cuts**. One gives unit weight to every original
   sample. The other gives unit weight only to cells with r≥5. Apply the
   same respective masks to blanks and use the reversed weighted cut for
   each reversed track. These are diagnostic, with no rescue of a primary
   failure.

Count a recovery only at the supplied order. Require ≥20/24 exact recoveries
and the three control limits per order to call that setting sensitive.
Separately, with the true M supplied and the integer origin ambiguity
removed using the simulated constant offset, report the fraction of
retained validation cells correctly labeled in both bands and the fraction
of **all** validation cells this covers, pooling counts across bursts in
each trial. This last readout has oracle information, bypasses the pass
rule and counts missed times as lost. No messages, pilots, absolute
label conventions or carrier control are inferred from the observations.
