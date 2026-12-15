# A phase grid on the bright parts of FRB 20220912A

**The receiver recovered inserted two- and four-sector grids across all
three bursts. No grid passed on the unmodified sky.** The eight-sector
replay still failed. The four-sector result is sensitive to a small change
in one burst, and a deterministic counter passed just as well as a message.

![Weights on the original sample clock and the limiting angular test in burst B3](coverage.png)

## What improved?

At each 16 µs sample we used the weaker of two simultaneous polarized
amplitudes relative to its off-burst noise. Both frequency sets had to
reach five noise units. Above that we weighted by squared strength up to
20 units. Products use the lowest weight across the entire interval.
A missing middle sample invalidates a two-step comparison. We froze the
chronological cut at 40% of cumulative triple weight before measuring
angles. The first burst selects the smallest common sector count among
2–16. Each burst estimates two angular origins and a cyclic label shift
on its early interval, then tests them on the rest. [Protocol](protocol.md)

| Recovery of the correct order in all three bursts, out of 24 | 2 sectors | 4 | 8 |
|---|---:|---:|---:|
| [Earlier receiver](../sector_sky/README.md), measured fluctuations | 0 | 0 | 0 |
| New split, every cell weighted equally | 20 | 0 | 0 |
| New split, bright cells weighted equally | 24 | 0 | 0 |
| New split, bright cells weighted by strength | **24** | **24** | **0** |
| Weighted, ideal synthetic phases with 1° error | 24 | 24 | 24 |
| Weighted, synthetic direction plus measured off-burst noise | 24 | 24 | 24 |
| Weighted, deterministic 31-step table and a counter at 1° | 24 | 24 | 24 |

The first four rows rotate the entire measured Q+iU, including its
noise, by a synthetic sequence. The new split also pools validation in
one interval instead of requiring three separate passes. This alone
accounts for much of the two-sector gain. In B3, weighting bright samples
moved the limiting four-sector two-step projection from **0.168 to 0.194**
against the required 0.18. At eight sectors B1 and B3 both scored about
−0.216. An optimistic replay with the original directions replaced and
recorded receiver noise added back passed at all three orders. It assumes
knowledge of the amplitude mask and omits burst self-noise.

**The 24 trials reuse the same phase errors.** At the injected order M,
raising a phasor to M cancels its sector label. The fractional doubling
trajectory cancels from each lag product up to a constant origin. The
one- and two-step projections therefore repeat exactly across full
rotations on a given burst. Only other conditions such as spread, order
ambiguity and label agreement vary. The four-sector margin reflects three
measured backgrounds. It is not a reliability estimate for new bursts.

## What the data support

No order passed the two-band acquisition in any unaltered burst. At four
sectors the early angular concentrations were 0.982–0.992 against a
maximum of 0.25. A nearly fixed direction can give large lag projections.
The matched blank and reversed sky also failed. Replays with one occupied
sector, unrelated labels between bands or unrelated fractional states
each passed 0/24 at each order. The table-and-counter imitation shows
that a passing signal would not establish a chaotic source or a message.
[Angles and controls](angles.csv) · [Replays](trials.csv) · [Summary](summary.csv)

The [frozen masks](selection.json) kept **2,281 of 3,476 held-out cells**.
Given the true order and the simulated origin to resolve the unknown
cyclic label convention, the median fractions correctly read in both
bands at four sectors were **92.7% of kept cells and 60.8% of all cells**.
These are conditional symbol checks. A working receiver still needs the
16 µs symbol clock, its alignment, a stable angular reference and a way
to name the sectors. The instrument measures twice the linear polarization
angle. It cannot provide the common electric-field phase.

## Reproduction and credits

Run `python -B verify.py` with NumPy to recompute the 720 joint trials
and all sky scores from [the compact sums](../repeat_sky/linear.npz).
It checks the time gaps, compares direct angles to complex arithmetic
and verifies the product cancellation. For the original calibrated data,
run `python -B ../source_phase/retrieve.py` if needed, then
`python -B verify.py --raw`. This uses the [source reduction](../source_phase/README.md)
and its Python dependencies. `python -B study.py --create` writes missing
tables. `python -B figure.py` renders the plot with Matplotlib. The
[plan](plan.json) and [implementation](implementation.json) hashes are
local reproducibility records.

Derived from D. M. Hewitt et al.,
[Dense Forests of Microshots in Bursts from FRB 20220912A](https://arxiv.org/abs/2308.12118),
[Zenodo data](https://doi.org/10.5281/zenodo.10552561),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We computed
new weights and phase measurements on the paired Nançay sums and
simulated controlled rotations and ordinary comparison signals.
