# Can the pulse longitude reveal a repeated word?

**Yes in strong replays on PSR J0953+0755. No repeat passed on the recorded sky.**
A 50-rotation word (about 12.65 seconds) added to the fitted Parkes
longitudes at ±1.024 ms was recovered in all 12 trials. The
[previous single-lag search](../repeat_sky/protocol.md) passed none of the
same trials and selected 100 in ten. Moving the measured profiles before
fitting the peak gave **11/12** recoveries. Both methods missed every
±0.256 ms replay.

![The recorded discovery spectrum, the first injection into measured powers and passes among strong replays](clock.png)

The first two panels have separate vertical scales. They show the weaker
of two simultaneous frequency sums in the first 1,300 rotations. The middle
panel uses the first strong replay applied to measured powers. The last
panel counts passes at any period. All passes on the two repeated-word
conditions were at the correct period.

## What changed

We retained the measured longitude in 64 µs bins, clipped extreme values
and compared **all** pairs separated by a multiple of each trial period.
At 50 rotations there are 16,250 pairs in each stretch, versus 7,800
at 100. Dividing the sum by the square root of that count favors 50
when both have the same mean product. The held-out stretches can veto
a period if an exact multiple or divisor scores better. The one failed
strong profile replay selected 25 in A and the later comparison rejected
it in favor of 50. We counted it as a miss. The earlier decision rule also
used a per-lag correlation floor. The gain belongs to the combined change
of measurement and test.

A second question asks whether the **shape** repeats. We let each later
folded profile shift once to line up with A. The shift must be the same
in both frequency sums. The null comparisons repeat this alignment.
The distinction matters when a different word starts in every stretch.

| Added signal in each stretch | Period passes | Period and shape |
|---|---:|---:|
| Same 50 signs, ±1.024 ms after peak fitting | 12/12 | 12/12 |
| Same 50 signs, ±1.024 ms before peak fitting | 11/12 | 11/12 |
| Same 50 signs, ±0.256 ms, either placement | 0/12 each | 0/12 each |
| Unrelated 50-sign words in A, B and C | 11/12 | 0/12 |
| Periods 47, 50 and 53 in succession | 0/12 | 0/12 |
| Independent signs on each rotation, either placement | 0/12 each | 0/12 each |

The last three controls used ±1.024 ms. Fresh words added after fitting at
25, 37, 50, 73, 100 and 127 rotations each gave 12/12 exact period and
shape recoveries. All 168 replays reuse the one Parkes recording.
Translating the whole measured gate also moves noise. The measured clock
and template stay fixed. These checks do not model an emitter or establish
a minimum detectable natural displacement. [Summary](summary.csv) ·
[Individual replays](trials.csv)

## Measured observation

Searching 16–128 rotations selected **119** in A. The 999 joint block
permutations gave an upper rank of 0.733 after the full search.
At the frozen period the later ranks were 0.443 and 0.577, with both
scores negative. B and C individually favored 79 and 52. The shape ranks
were 0.174 and 0.970. Removing recorder-row correction or keeping shuffled
blocks local did not produce a pass. [Sky results](sky.csv) ·
[All period scores](scan.csv)

The two sums share the pulse and receiver. Changing subpulse shapes can
shift an estimated peak. The displaced comparison can include emission
and effects of baseline removal. Block permutations assume exchangeability
and the three stretches are contiguous pieces of one observing run.
This is a test of repeating spin longitude in total power. It cannot
determine a radio carrier phase, identify a chaotic generator or attribute
a repeating profile to an intentional message.

## Reproduction and credits

The [procedure](protocol.md), [input hashes](plan.json) and
[implementation hashes](implementation.json) were recorded before this
follow-up was scored. They are local content checks. From this directory
run `python -B verify.py` offline with NumPy and SciPy. It recomputes the
three sky tests and the replay selections, checks the direct pair sums
and uses the saved replay ranks. `python -B verify.py --full` also
recomputes every replay permutation. `python -B study.py --create`
rebuilds missing tables. `python -B figure.py` uses Matplotlib.

Derived from Di Li, James Green, George Hobbs, Lawrence Toomey, Andrew
Cameron, James Dempsey, Jingbo Wang, Jane Kaczmarek, Shi Dai, Lei Zhang,
Shen Wang, Weiwei Zhu, Zhichen Pan, Chenchen Miao and Mao Yuan (2019),
[Parkes observations for project PX500 semester 2019APRS_25, v1, CSIRO](https://doi.org/10.25919/5da6f31a8ac95),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We reused
the [reduced gates and template](../parkes_count/README.md), estimated
peak coordinates in two bands, simulated shifts, folded the measurements
and compared repeated profiles.
