# Do the two circuit readouts cancel in Figure 4?

**One subtraction fits closely after a factor of two. The other does not
transfer as cleanly. The two displayed errors do not cancel.** This is a
check of Figure 4 in [Wagemakers, Buldú and Sanjuán, EPL 81, 40005 (2008)](https://doi.org/10.1209/0295-5075/81/40005).
The comparison uses only this illustration from the [URJC manuscript](https://hdl.handle.net/10115/81697).
The [other readout illustration](../duplex/protocol.md) has different
timing, labeling and scales. We did not combine the two.

## Local subtraction

In panels a and b let U and V be the black local oscillator outputs and
Rb and Ra the red inputs. In c and d let Y and X be the solid readouts
and B and A the dashed commands, respectively. If the panels share time
and units, Y = Rb − U, X = Ra − V, Rb = V + B and Ra = U + A. Thus
Y − B and X − A should be opposite. This last test needs only the right
panels and avoids relying on the color assignment on the left.

We calibrated each panel separately from its own major ticks. Fits use
300–375 ms and evaluation uses 425–500 ms, leaving a 50 ms guard.
The two windows have 375 interpolated points each. The dashed copies sit
around 0.72–1.04 on their axes, so comparisons that use them allow an
early constant offset. The nominal subtraction of the left curves has
no free offset. The [fixed criterion](protocol.md) was RMS ≤0.015 for
every relation, plus correlation ≥0.99 for the four individual traces.

| Observation versus prediction | Later correlation | Nominal RMS | Early signed gain | Later RMS with gain and offset |
|---|---:|---:|---:|---:|
| Y versus Rb − U | 0.998 | 0.1110 | +2.008 | 0.0074 |
| X versus Ra − V | 0.854 | 0.1481 | +1.503 | 0.0591 |
| Dashed B versus Rb − V | 0.954 | 0.0561 | +1.622 | 0.0344 |
| Dashed A versus Ra − U | 0.939 | 0.0599 | +1.616 | 0.0402 |
| X + Y versus A + B | 0.968 | 0.0521 | +1.012 | 0.0525 |

All entries use zero shift. Errors are in displayed ordinate units. The
plot alone does not establish a common voltage calibration. The text
mentions 0.4 V, while the two dashed excursions span about 0.314 on their
axes. Allowing independent red and black gains in c gave +2.008 and
−2.008. The matching shape in this panel is consistent with subtraction
followed by scaling.

## Joint residual and timing

* After removing each error's early mean, their later correlation was
  **−0.231**. Their sum had RMS **0.0521**, or 0.892 times the root sum
  of individual mean squares. An exact-cancellation simulation on these
  time grids gave 0.0010 RMS and 0.0017 after simulated display rounding.
  Moving the sampling grid by ±0.1 ms or using nearest vertices gave
  0.0514–0.0525 on the plot. The numerical interpolation checks cannot
  bound errors in the acquisition.
* Y − B tracked V − U at correlation 0.972. X − A tracked U − V at
  only 0.301. An unrestricted gain for the latter was **negative** in
  training and gave a negative correlation on evaluation. There is
  little support for one common error entering both with opposite signs.
* Shifting the whole predictor over ±24 ms with a signed gain favored
  zero for Y and −12.8 ms for X. The latter is close to a full pulse
  interval and still gave 0.0501 RMS. For the sum the calibration chose
  −0.1 ms, giving 0.0495. Shifting *only* the red inputs by ±18 ms
  gave raw readout errors of 0.577–0.602. The paper describes delay
  compensation. Adding the synchronization example's delay again does
  not recover the displayed relations. A positive shift samples the
  predictor later. [All fixed probes and fitted lags](sensitivity.json)
* Dashed A and B have 20 and 16 resolved pulses over 19 inferred slots
  each. Midheight centers give **12.1361 and 12.1362 ms** per slot
  (about 82.4 per second). At 40% and 60% height both estimates stay
  within 0.001 ms of 12.136. The nominal 80 bit/s spacing of 12.5 ms
  gives about 2.1 ms RMS phase drift after fitting only an origin.
  The fitted-spacing scatter is 0.012–0.013 ms. The right-axis tick
  residual reaches 0.017 ms. These are aggregate timings of filtered
  pulses in a short drawing. Neither the underlying bit clock nor the
  nature of missing pulses can be established here.

The fixed identities fail **as plotted**. Distinct gains, filtering,
alignment or acquisitions could break this comparison even if the
circuit works as described. Exact joint cancellation is an arithmetic
property of the matched equations and would require access to both
local readouts. It cannot by itself identify a chaotic link.

## Reproduction

[Extraction summaries](extraction.json) · [Measurements](measurements.json)
· [Design](plan.json) · [Implementation](implementation.json) ·
[Result hashes](records.json)

Run `python -B verify.py` offline to check the hashes, scale, closure
algebra, synthetic controls and lag selection summaries. With NumPy, SciPy
and pypdf installed, `python -B verify.py --raw` reruns every fit and
independently checks absolute differences, gains and native half-height
crossings. It reads a local `scratch/wagemakers.pdf` here or in the
sibling duplex folder. `python -B verify.py --fetch` reads the pinned
[manuscript](https://burjcdigital.urjc.es/server/api/core/bitstreams/65e8d739-543f-44de-883b-ad5d55a648e3/content)
into memory if missing. `python -B study.py --create` writes any missing
aggregate tables. The eight paths are processed in memory. Only summaries
and hashes of the native coordinates are distributed.
