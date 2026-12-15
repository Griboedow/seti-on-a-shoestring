# Published laser decisions from Spitz et al. (2021)

Olivier Spitz, Andreas Herdt, Jiagui Wu, Grégory Maisons, Mathieu Carras,
Chee-Wei Wong, Wolfgang Elsäßer and Frédéric Grillot,
[Private communication with quantum cascade laser photonic chaos](https://doi.org/10.1038/s41467-021-23527-9),
*Nature Communications* **12**, 3327 (2021), Figs. 2b,d,f,h and 3b, pp. 5–6.
© The Author(s) 2021, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The numeric files here are adaptations under the same license. We extracted
the vector stroke endpoints and labeled tick positions, converted them to
binary arrays and added channel labels and digitization checks. The article
lists the underlying experimental data as available from the authors on
request. The displayed decisions do not retain the optical field, the
analog chaotic waveforms, sample jitter or soft decision amplitudes.

## Reading the files

`decisions.npz` contains five unsigned byte arrays, `fig2b`, `fig2d`, `fig2f`,
`fig2h` and `fig3b`. Row zero is bit 1 within each panel. The `channels` array
gives the column order. Green is the original message, red is the transmitter
(master) decision, cyan is the receiver (slave) decision and purple is the
decision from combining the analog signals. The purple column is read directly
from the chart. Computing the XOR of red and cyan would change its meaning.

| Figure | Decisions | Green ones | Red errors | Cyan errors | Purple errors |
|---|---:|---:|---:|---:|---:|
| 2b, synchronization | 791 | 176 | 171 | 212 | 56 |
| 2d, first interval | 191 | 44 | 48 | 88 | 18 |
| 2f, later interval | 191 | 44 | 44 | 102 | 9 |
| 2h, crossed intervals | 191 | 44 | 48 | 101 | 52 |
| 3b, anti-synchronization | 191 | 84 | 86 | 75 | 12 |

Errors count disagreements with green in the same panel. All 15 counts
match the printed labels. The 0.5 Mbit/s rate gives a nominal 2 µs per
message bit. The plotted samples are decision indices. In particular,
the slopes between adjacent decisions do not resolve physical rise times.

## Alignment and limits

Each panel has its own horizontal scale. The path endpoints mark the first
and last decision centers, so the grid has **N − 1** intervals. The
midpoint of the two vertical levels separates zeros and ones. Two other
reconstructions check this choice independently of the error counts.

* For each stroke, use the mean horizontal width of its sloping segments
  as a one-bit ruler. Round each segment length in these units and expand
  the constant runs. This recovers 791 or 191 centers on each trace without
  specifying a count or using tick labels.
* Fit position versus bit number using the printed tick marks alone. In
  Fig. 3b the labeled marks are 7, 19, 59, 99, 119, 159 and 191. The final
  tick agrees with the last point. The tick fit, run decoding and endpoint
  interpolation agree at all 6,220 positions across the 20 tracks. Moving
  each sample by ±0.25 bit also leaves every decision unchanged, with the
  first and last values held constant outside the path. The largest vertex
  and labeled tick offsets from the endpoint grid are 0.090445 and
  0.074906 bit, respectively.

Several details matter for subsequent use.

* The Fig. 2b green sequence repeats a 50-bit word containing 11 ones.
  All 11 lie in its first 41 positions, so 15 copies plus 41 bits contain
  **176** ones. The text gives 174 errors for guessing all zeros. We
  retain the plotted values. Fig. 3b repeats a 100-bit word with 44 ones.
  Its 191 displayed bits give the reported 84 errors for guessing zeros.
* The paper describes 2d and 2f as bits 1–191 and 401–591 of 2b. The
  caption starts the latter range at 400. Comparing at the prose offsets,
  green matches both intervals exactly. The red, cyan and purple series
  disagree with 2b at respectively 12, 51 and 6 positions for 2d, and
  66, 90 and 22 for 2f. The panels cannot be spliced as literal slices
  of the global decisions or counted as independent transmissions.
* For 2h the caption and prose pair the slave from 2d with the master from
  2f. Its red decisions instead match 2d exactly and differ from 2f in 68
  positions. Its cyan decisions differ from 2d at 73 positions and from
  2f at 63. These discrepancies concern the plotted decisions. The graphs
  alone cannot establish what analog signals or thresholds were used.

## Reproduction

The [publisher PDF](https://www.nature.com/articles/s41467-021-23527-9.pdf)
is 2,199,270 bytes with SHA-256
`42805aae7c31687b4778ef7f4f3463cc9281289b8a9f030bb2536cdc524aea79`.
The parser follows graphics state, affine transforms and stroke colours.
It retains long decision paths and checks that every cubic section of
these paths is horizontal and monotone before storing only its endpoint.
`paths.npz` stores these vertices in PDF points and the labeled tick
coordinates. `audit.json` records the alignment and error checks by track.

From this directory, `python verify.py` reproduces the decisions and checks
the aggregates offline with NumPy. For extraction, install `pypdf` (tested
with 7.4.0) and run `python extract.py --download`. This caches the pinned
file under `scratch/spitz.pdf` if missing and rebuilds the two archives
and audit. With a local copy, `python verify.py --raw` also verifies the
PDF hash and compares its paths and ticks with the saved coordinates
without downloading anything.
