# Do the four panels in Figure 4 close the additive circuit equations?

[Wagemakers, Buldú and Sanjuán, EPL 81, 40005 (2008)](https://doi.org/10.1209/0295-5075/81/40005)
describe simultaneous chaos masking, an input shift to account for the
coupling delay, and shaped 80 bit/s commands. Their
[manuscript](https://hdl.handle.net/10115/81697) gives an 18 ms delay in
the synchronization example and a tunable 0–20 ms line. The paper does
not supply the digitizer clock or calibration for Figure 4. The
[companion audit](../duplex/protocol.md) used the later illustration.
Its incomplete cancellation is already known. The present test uses
only the eight polylines of Figure 4, whose colors, labels, supports,
tick geometry and rounded vertex counts have been inspected. This is a
consistency check on a visible plot. There is no independent laboratory
record or blind message inference.

## Prediction before any numerical trace comparisons

In panel a take the black curve as U = Va and red as Rb = Vb + Mb.
In b take black as V = Vb and red as Ra = Va + Ma. The top right c
shows Y, nominally Rb − U, and a vertically displaced dashed B = Mb.
The lower right d shows X, nominally Ra − V, and displaced dashed
A = Ma. Color assignment follows the drawn order and polarity.
If all panels share samples in matched units after timing compensation:

1. Y = Rb − U and X = Ra − V, without any zeros or gains to estimate.
2. Rb − V should have the shape of dashed B and Ra − U that of A.
   Equivalently Y − B should track V − U and X − A its negative.
3. Independently of either left panel, (Y − B) + (X − A) should be
   constant. Thus the two centered local errors should be opposites.

Use the labeled ordinates of each panel, without assuming that a unit
equals a calibrated volt at every location. For comparisons involving
a dashed curve allow **only** a constant equal to the early mean of
the corresponding difference. For each of the first two predictions
require a later RMS discrepancy ≤0.015 displayed units and Pearson
correlation ≥0.99 for each individual readout and each inferred command.
For joint closure require the same RMS bound on the centered sum.
Also report the signed residual correlation, normalized sum RMS and
the two error-versus-oscillator comparisons. A zero error pair can
make the correlation undefined. The 0.015 allowance is a plotting
tolerance, 5% of a roughly 0.3-unit command excursion visible in the
figure. It is not a measured error bar.

## Fixed timing, calibration and diagnostics

* Read page 4 at the pinned PDF digest. Follow the line strokes and
  dash states. Fit an affine time and ordinate axis separately in each
  frame against its plotted major ticks. Use 0.3, 0.4, 0.5 s, and
  either 0 to 1.5 in 0.5 steps (left) or 0 to 1 in 0.2 steps (right).
  Retain axis residuals, support, path sizes, shapes of the time grids,
  ranges and quantized hashes. Never distribute coordinates, waveform
  samples, inferred bit sequences or the source manuscript.
* Use linear interpolation at 0.2 ms midpoint spacing in [300,375) ms
  for calibration and [425,500) ms for evaluation. This reserves a
  gap for lag trials. No circular shifts, extrapolation or pairing by
  vertex number. Report the same fixed tests one half-step earlier
  and later, and with nearest-vertex interpolation at the nominal times.
* For every readout, inferred command and the sum, compare the right
  observation at t with a predictor at t+δ. Include δ = 0, ±0.2 and
  ±18 ms. At each shift show the primary unit-gain convention plus
  the unrestricted signed slope and intercept from the first interval.
  Additionally choose δ on that interval by minimum training squared
  error after fitting slope and intercept, scanning −24 to +24 ms in
  0.1 ms steps. Break ties by smallest absolute lag then lower signed
  lag. Freeze the coefficients and lag for the later interval.
* Check a **relative** input delay too. Predict the right solid curve
  with red(t+δ) minus the local black(t). Predict each dashed shape
  with red(t+δ) minus the opposite black(t). Use the same signed fits
  and shifts. Separately fit an unrestricted intercept and independent
  red and black coefficients at zero relative lag and at their own
  best training lag. Nominal coefficients are +1 and −1. A better
  diagnostic fit does not repair the fixed prediction. As a sensitivity
  check for joint closure, compare the two early-centered errors under
  these same timing and signed-gain tests. A period-sized lag can
  masquerade as compensation on repetitive waveforms.
* For the dashed timing check locate resolved pulse maxima of ≥45% of
  that trace's full excursion in prominence, separated by ≥6 ms. Use
  a 0.05 ms interpolation grid restricted to [276,524] ms. Refine each
  maximum to the center of the full contiguous half-height component
  around it, excluding components clipped by that interval. Compare
  separations with the nearest positive number of nominal 12.5 ms slots
  and report an illustrative linear fit to this slot index, scatter
  and timing sensitivity at 40% and 60% height. Use aggregate spacings
  only. Missing maxima, asymmetric shaping and a short panel preclude
  reconstructing an acquisition clock or rate from peaks alone.
* Check the arithmetic on synthetic exact additive signals. Use the
  left black and the two dashed traces as piecewise-linear source
  functions, evaluating the implied sums and signed outputs on the
  real plotted grids. Remove one training mean per dashed command
  before synthesizing. For the six non-command paths round ordinates
  and times to a nominal 0.2 unit of drawing coordinates on each axis
  (about 0.02 point), using only monotone interior vertices. Compare
  the held-out discrepancies with the unrounded synthetic result.
  This tests numerical alignment and plausible display quantization
  under exact relations. Resampling an already drawn source cannot
  measure the instrument precision.

All checks use the same short illustration. If the panels represent
different filtering, delays, scales or acquisitions, discrepancies can
describe only the plotted curves. Closure is an algebraic identity of
the matched model even for linear signals and perfectly ordinary noise
entering the two outputs with opposite signs.
