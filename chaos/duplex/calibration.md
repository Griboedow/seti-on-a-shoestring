# Digitizing a two-way circuit experiment

[Wagemakers, Buldú and Sanjuán, EPL 81, 40005 (2008)](https://doi.org/10.1209/0295-5075/81/40005)
present a pair of mutually coupled Mackey–Glass circuits. This audit covers Figure 5
on page 4 of the [URJC manuscript](https://hdl.handle.net/10115/81697). It checks
how closely two drawings of each command agree. It does not evaluate decoding.

## What the drawing preserves

I checked the labels and colors against a Poppler rendering. All seven paths are
strictly increasing in time and span approximately 2.439944–3.140050 s.
The seven major time ticks give a maximum absolute fit residual of 30.3 µs.
The corresponding residuals are 28.8 µV in the upper panel, 23.8 µV in the
middle and 0.000169 displayed units in the bottom panel. These measure axis
rounding only. The artwork supplies no instrument precision or sample clock.

| Local key | Panel and color | Displayed quantity | Vertices | Largest gap (ms) |
| --- | --- | --- | ---: | ---: |
| `ma` | Top, black | Command on the Ma axis (V) | 1,679 | 20.982 |
| `blue` | Top, blue | Recovered signal (V) | 1,752 | 0.424 |
| `mb` | Middle, black | Command on the Mb axis (V) | 1,537 | 77.382 |
| `red` | Middle, red | Recovered signal (V) | 1,752 | 0.424 |
| `blue_copy` | Bottom, blue | Offset command (about 0.70 to 0.95) | 1,679 | 21.050 |
| `red_copy` | Bottom, red | Offset command (about 0.40 to 0.65) | 1,537 | 77.451 |
| `difference` | Bottom, black | Published absolute difference | 1,753 | 0.424 |

The bottom axis carries an algebraic label without an explicit unit. Its
offset copies have different scales from the upper commands. The Figure 5
caption associates blue with circuit A and red with B. Section IV and Figure 4
discuss recovery of the other participant's message. Keys here refer only
to the displayed panels and colors. Neither direction nor time has been
reversed. The upper black strokes rise by about 0.125 V on the drawn axes.
Section IV mentions a selected message amplitude of 0.4 V. No conversion
between the two is assumed.

## Two renderings of each command

| Pair | Edges in each | Mean delay of copy (µs) | Max absolute delay (µs) | Total unequal duration (ms) |
| --- | ---: | ---: | ---: | ---: |
| Ma and blue copy | 31 | 97.73 | 141.74 | 3.030 |
| Mb and red copy | 28 | 98.14 | 107.59 | 2.748 |

Each pair agrees in initial and final level and in every edge direction.
All copy crossings occur slightly later. This is a relative displacement
within the drawing. No physical delay can be inferred from it. The shortest
time between consecutive crossings is 9.188 ms in all four renderings.
The nominal 80 bit/s in the text would give 12.5 ms. Simply dividing the
panel duration by that nominal interval cannot establish the bit count.
A long flat stroke can omit intermediate vertices, and the two copies share
the same underlying experiment.

## Reproduction

Use the repository Python environment with NumPy, requests and pypdf
(tested with pypdf 6.21.4). From this directory run

```sh
python verify_extraction.py
python traces.py --fetch
python verify_extraction.py --full
```

The first command works offline even without the source. It checks hashes,
axis fits, the inventory and synthetic transitions, plus cached arrays if
present. The second downloads the [PDF](https://burjcdigital.urjc.es/server/api/core/bitstreams/65e8d739-543f-44de-883b-ad5d55a648e3/content)
only if missing. Omit `--fetch` with a local `scratch/wagemakers.pdf`.
The last command re-extracts all paths offline and compares them with
`scratch/figure5.npz`. No source, render or vertex arrays are distributed.
The archive lists open access without a redistribution license in its record.

```python
from traces import load, edges

curves = load()
t_s, volts = curves["blue"].T
transition_s = edges(curves["ma"])
```

Each array is a separate ordered set of native vertices, with seconds
in column zero and the displayed ordinate in column one. Do not join
traces by row index. `edges` takes any of the four two-level commands.
Each level is defined relative to that trace's extremes. There is no
level clipping, interpolation onto a common grid or alignment correction.

The [protocol](extraction.md) records prior inspection. [Extraction metadata](extraction.json)
give the input SHA-256, major ticks in tenths of a PDF point and affine
coefficients (displayed value equals slope times coordinate plus offset).
Trace digests use row-major pairs rounded after multiplication by 10⁸, then
encoded as little-endian signed 64-bit integers. This quantization applies
only to verification. The [file hashes](extraction_lock.json) use LF endings.
