# A periodic wave can pass the sector receiver in only one time direction

**A sine wave in the measured phase plus its third harmonic reproduces a six-cell signal that both causal receivers accept forward and reject backward.** The reverse angular checks still pass. Reversing time shifts the inferred sector boundary by half a sector, so the apparent label changes disappear. Five- and ten-cell tables give a second mechanism. Their reversed angular products fail.

The [original tracker](../sector_track/protocol.md) tests sector order two at a supplied clock, fits an axis from earlier readings and compares two frequency sets. This [predeclared follow-up](protocol.md) changes the source while keeping that receiver fixed. The [derivation](theory.md) characterizes exact periodic solutions and gives a separate check for short repeats of the full angle.

## Which direction passes?

For the fractional cycle 1, 2, 4, 8, 7, 5 divided by 9, we tried all 64 binary label words of length six. With equal weights and no noise, both receivers passed **56 words in both directions, four forward only and four backward only**. All 64 passed the reversed angular gates. The forward-only words were 111000, 000111, 010010 and 101101 in this alignment.

The following counts are identical for the local constant and split affine receivers. Each row uses 24 paired synthetic replays with independent 1° rms read errors per band. A one-way pass requires acceptance forward and rejection on reanalysis of the same readings backward.

| Repeated fraction and labels | Forward | Reverse | Forward only | Short repeat flagged |
|---|---:|---:|---:|---:|
| Six cells, 111000 | 24 | 0 | 24 | 24 |
| Same six cells, 001100 | 24 | 24 | 0 | 24 |
| Same six cells, fresh fair labels | 24 | 24 | 0 | 0 |
| Five cells, 00110 | 24 | 0 | 24 | 24 |
| Ten cells, 0011001100 | 24 | 0 | 24 | 24 |
| Centered PSK, 111000 | 0 | 0 | 0 | 24 |

The five-cell fraction starts at 3/31. It is the shortest exact cycle with a strict margin below the 0.25 dispersion limit. Its reverse one-step score is 0.438, above the 0.35 cut, while the two-step score is −0.189, below 0.18. [All cycles through length six](orbits.csv)

## An ordinary modulation and finite exposure

At integer ticks the six-cell 111000 table has phase $\pi+(\pi/9)[2\sqrt3\sin(\pi t/3)+\cos(\pi t)]$. We shifted the sampling origin through 64 equally spaced offsets over one tick. For the finite exposures we integrated the complex vector before taking its angle. The entries count forward-only passes. The denominator is a grid of sampling phases, with no assumed distribution of physical sources.

| Exposure in ticks | Local constant | Split affine |
|---|---:|---:|
| Instantaneous | 13/64 | 9/64 |
| 1/4 | 13/64 | 9/64 |
| 1 | 10/64 | 9/64 |

Removing the third harmonic gave zero passes in all six comparisons. The two-tone construction needs a specific relation between modulation and sampling. No claim is made that an actual source has these frequencies or phases.

## Previously measured backgrounds

We added the fixed tables to the measured angles from **FRB 20190624B, 20190423A and 20190617A**. For each receiver on each burst, every cyclic start passed in the forward direction alone for 111000 (6/6), the five-cell table (5/5) and the ten-cell table (10/10). All intervals and reversals had sufficient exposure. No matched blank passed. The 001100 table passed one way on 3/6 starts with the local constant receiver on 20190624B only. Fresh-label trials passed one way there in 12/24 cases with that receiver and zero in the other five comparisons.

A separate lag check on the original angle flagged every fixed table and none of the fresh-label trials. For independent fair binary labels its [false-flag bound](theory.md) is below 0.000358 per record before selection. Smooth natural rotations can trigger it. Tests at lags 1–10 leave longer tables unresolved. [All outcomes](results.csv)

These insertions rotate the entire measured vector including its noise. Starts on one background share the same errors. The three observations had already been studied, including a [partial channel selection](../chime_grid/partial.md) on 20190423A. We used the [derived interleaved frequency sums](../chime_grid/README.md) from [CHIME/FRB Baseband Catalog 1](https://arxiv.org/abs/2311.00111), [Pandhi et al.](https://arxiv.org/abs/2401.17378) and the [CANFAR release](https://doi.org/10.11570/23.0029). These are rotations of the phase of Q+iU, twice the polarization position angle. The study makes no new sky detection.

Run `python -B verify.py` offline with NumPy. It checks the [local input hashes](plan.json), reconstructs the orbits from binary words, checks the five-cell margins with rational arithmetic, doubles the integration resolution and repeats all tables.
