# Reading recent coupling history from a six-circuit experiment

**A short record of three voltages revealed whether the coupling had
been increasing or decreasing.** At 70 kΩ, a phase alignment threshold
calibrated on one sweep classified 71 of 80 blocks on the next sweep
and 75 of 80 on its other three channels. Preserving just one sinusoid
per channel retained most of that performance. The result supports a
readout of hysteresis. It gives little reason to prefer the irregular
waveform for this task.

[Leyva et al. (2012)](https://doi.org/10.1103/PhysRevLett.108.168702)
already found a hysteresis loop in a star of six coupled chaotic
Rössler circuits. At intermediate coupling, the oscillators could
remain aligned after a stronger interaction or dispersed after a weaker
one. We tested short-window readout, transfer to another sweep, and
which parts of the waveform a reader needs. The two triplets share
the same apparatus and digitizer.

## Two tests in order

1. **Stability of phase differences failed.** In the [initial test](protocol.md)
   the magnitude of the time-averaged phase difference phasor was high
   even at weak coupling. Oscillators at a nearly constant offset can
   point in very different directions. The [calibration scan](coarse.csv)
   chose index 36. At 34–38 the [fixed reader](scores.csv) scored
   35/80 and 39/80 on the next sweep.
2. **Simultaneous phase alignment transferred.** The paper averages
   the magnitude of the instantaneous mean phasor over time. Its
   definition of S on [page 2](https://arxiv.org/pdf/1203.6508#page=2)
   is unnumbered, correcting the Eq. 4 reference in our frozen
   [follow-up plan](alignment_plan.md). We used Hilbert phases in place
   of crossing times. An [exploratory look at experiment 2](alignment_scan.csv)
   showed a large separation at 41, 46 and 51. We fixed 44–48 before
   opening those experiment 3 files. Both triplets informed this design.
   Only columns 1–3 supplied the threshold. This was a follow-up within
   the same sweeps, with different settings and a different observable.

Each file supplies eight consecutive blocks of 1,024 samples. The reader
uses the middle 896 after computing analytic phases. On experiment 2
the [triplet medians](alignment_training.csv) were 0.4664 increasing and
0.8487 decreasing. Values above 0.65754 predict decreasing coupling.

| Experiment 3 at 70 kΩ, settings 44–48 | Channels 1–3 | Channels 4–6 |
| --- | ---: | ---: |
| Simultaneous alignment | 71/80 | 75/80 |
| One cosine per channel at the strongest Fourier bin, retaining its phase | 69/80 | 72/80 |
| Best individual channel using voltage scale | 64/80 | 69/80 |
| Best individual channel using mean voltage | 51/80 | 49/80 |
| Strongest frequency bin alone | 40/80 | 40/80 |
| Stability of phase differences at these same settings | 63/80 | 38/80 |

Both triplets passed the 80% target and all five individual settings
exceeded 75%. Each correctly classified every decreasing block and
31 or 35 of the 40 increasing blocks. Neither margin over the strongest
single-site statistic or the phase-preserving cosine control reached
the planned ten percentage points. The cosines use measured phases.
This control cannot establish that periodic circuits would produce
the same history dependence.

## Where the result holds

* The upward files were 44–48 and the corresponding downward files
  159–155. On inner settings 45–47, moving the descending match one
  file either way retained 42/48 and 44/48. The paper's nominal increment
  of 0.00075 implies a span of 0.003 across four increments. The archive
  provides no verified origin for converting indices to absolute coupling.
  The quoted 70 and 55 kΩ are **internal resistances**, distinct from
  that swept coupling.
* On distant settings 31 and 61 together the same reader scored 17/32
  and 16/32. At 55 kΩ on 44–48 it scored 45/80 and 49/80. Separate
  55 kΩ calibration gave 33/80 and 26/80. That last result is well below
  half, so these checks do not exclude every order effect.
* These are repeated blocks within one validation sweep per resistance.
  File order also tracks acquisition time. The controls constrain simple
  drift, while heating, component differences and sweep timing remain
  possible contributors. The archive provides neither randomized writes,
  retention during a pause, nor a verified sample clock. A usable transmitter
  would still need a controllable excursion in either direction and a
  repeatable return to the same setting.

## Reproduce

From this directory run `python verify.py` for the offline recount using
the Python standard library. With the repository dependencies,
`python verify.py --fetch` retrieves about 33 MB from
[Zenodo](https://doi.org/10.5281/zenodo.14146078) into ignored `scratch/`
and replays both studies. Use `python verify.py --raw` for a cached replay.
HTTP byte ranges read only ZIP directory tails and 126 member prefixes.
The [first](sources.json) and [second](alignment_sources.json) inventories
pin both compressed prefixes and the first 8,192 complete rows by SHA-256.
These are partial downloads. Whole-archive MD5 and member CRC checks
would require the complete files. The [results](alignment_scores.csv)
can also be recounted from [per-block features](alignment_e3.csv).
Column suffixes 1–3 index channels within the triplet whose first channel
is named in `triplet`.

Source credit goes to J. R. Sevilla Escoboza, I. Leyva Calleja,
I. Sendiña Nadal and J. Martín Buldú, [dataset version 1](https://zenodo.org/records/14146078),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The reductions,
reader comparisons and interpretation are ours.
