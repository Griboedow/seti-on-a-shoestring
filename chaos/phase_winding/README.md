# Phase doubling in hardware and the accuracy needed for a small kick

**All three experimental phase plots favor +2. None is narrow enough for
the constant-offset bound tested here.** Even after summarizing each input
phase cell by a single central direction and allowing 5% of cells outside
the fitted arc, the smallest half-width was 25.88°. The benchmark ±π/32
upstream displacement would shift the ideal one-step output by ±11.25°.

The published experiments already identified expanding phase maps.
This [audit](protocol.md) checks the width on a specific angular scale.
There is no transmitted message in the plots. The measured circuits
implement positive phase doubling. The [negative map in a parametric
design](https://doi.org/10.1134/S1063784210120017) comes from a different
calculation, Eq. (9) in [the Russian paper](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf).
These hardware data cannot validate that design.

## What the diagrams resolve

For a candidate multiplier g and plotted transition x → y, calculate
the circular residual y − gx. Average its unit phasor in each of 64
equal input-phase cells, then average the occupied cell means equally.
Strength is the magnitude of this last mean. A perfect fit with any
constant offset has strength one. For each width fit the most favorable
constant separately by taking the shortest circular covering arc.
Widths below are **half** its angular length.

| Return diagram | Strength +2 | Strength −2 | All ink, +2 | 95% of cell directions, +2 |
| --- | ---: | ---: | ---: | ---: |
| 2006, two oscillators, N=8 | 0.966 | 0.031 | 33.93° | 25.88° |
| 2006, two oscillators, N=4 | 0.916 | 0.057 | 55.68° | 31.81° |
| 2008, delayed feedback, N=6 | 0.943 | 0.060 | 52.15° | 34.70° |
| 2008, numerical comparison, N=6 | 0.985 | 0.034 | 41.88° | 15.41° |

N counts carrier periods per modulation period. The drawings are
[Figure 9b,d in Kuznetsov and Seleznev (2006)](https://doi.org/10.1134/S1063776106020166)
and [Figure 2b in Kuznetsov and Ponomarenko (2008)](https://doi.org/10.1134/S1063785008090162).
The lower 2008 diagram is the experiment. The upper one is numerical.
All hardware panels have at least 97% cell occupancy at 32, 64 and
128 cells. The weakest +2 strength exceeds 0.915, and the strongest
other [integer candidate](strength.csv) from −4 to +4 is below 0.193.
This is comparative alignment, not a proof of a topological degree.

The images contain single-bit ink, with no meaningful grayscale cutoff
to tune. Poppler renders confirm that phase increases rightward and upward.
The 2008 image transform reverses the vertical direction relative to the
2006 image objects. Treating the two raw rasters identically could reverse
the inferred sign. [Axis calibration](geometry.json) uses the 2006 frames
from −π/2 to 3π/2 and the labeled 0, 2, 4, 6 radian ticks in 2008.
Treating the 2008 frame instead as one full turn gives 51.61° for the
experimental all-ink radius. Letting each ink center move two native
pixels in either coordinate changes its residual by at most 3.53° in
2006 or 2.45° in 2008. The optimum all-ink radius obeys the same bound
by the triangle inequality. These [sensitivity checks](width.csv) cover
the printed geometry only. Cell coverage is not a probability of success.

## Why this matters for the receiver

With a known initial phase and constant offset, a residual strictly
below 2δ would preserve the sign of a single ±δ kick before either
doubling. With four equally spaced reads and unknown initial phase,
offset and drift, the [integer contrast](../kick_reference/theory.md) has
weights (−2, 5, −4, 1) for +2 and (2, −3, 0, 1) for −2. Only the latter
can omit read 2 under those assumptions. For either sign the middle
kick contributes magnitude 4δ and the update disturbances contribute
ν₀ − 2ν₁ + ν₂. Ignoring read noise, an individual bound a < δ = 5.625°
would suffice against arbitrary update errors. The figure geometry
exceeds both tolerances. State-dependent curvature, unresolved variables,
instrument noise and line thickness all contribute. A nonlinear reader
could compensate a repeatable distortion.

Even knowing **every pair count** would leave the three-update test
underdetermined. Consider cyclic sequences `00010111` and `00110011`,
where each digit multiplies q = π/20. Both have two of each ordered
binary transition. Across their eight possible starting positions the
zero-kick statistic R = 2y₀ − 3y₁ + y₃ has mean square 3q² and 5q²,
respectively. The inequality |R| < π/8 holds in seven versus four windows.
Thus temporal order matters even without pixel uncertainty. No physical
kick response, bit error rate or missing-read recovery can be inferred
from these unordered drawings.

## Reproduce

Run `python verify.py` with NumPy for hash, synthetic, geometry and
aggregate checks. Add `--fetch` with requests, Pillow and pypdf (tested
with 6.21.4) to download and verify the [2006 manuscript](https://sgtnd.narod.ru/papers0/2006JETPE.pdf)
and [2008 paper](https://journals.ioffe.ru/pjtf/2008/18/p1-8.pdf) and
repeat all measurements. Use `--raw` for cached replay. No images or
coordinates are redistributed.

The [initial lock](plan.json) preceded reduction. The first parser stopped
before writing scores because two tick marks in the simulated 2008 panel
start 0.001 PDF point apart. The [corrected parser](parser.json) keeps
the horizontal tick for the vertical calibration. The protocol is unchanged.
