# Optical response after a digital pulse

An erbium fiber laser kept its harmonic pump while the added digital voltage returned to zero. Can the light then identify which of two pulse amplitudes was used? We held out nine frequency pairs from [a public laboratory experiment](https://data.mendeley.com/datasets/ctnhmgbrzz/1), calibrated on the first column of each recording and tested on the next two. The decoder sees four cycles of light relative to a phase-matched baseline before the pulse. Timing comes from the digital monitor.

**43 kHz was the only pair to pass the timing test.** From 23 to 116 µs after offset, balanced accuracy was 98.1% and 97.3% in the two test columns. A conventional linear receiver assuming a response proportional to input amplitude scored 98.8% and 99.0%. None of the nine pairs passed the [stricter comparison with linear receivers](protocol.md).

![Pre-pulse, early and late readout across nine frequencies, with the linear and digital controls at 43 kHz](timing.png)

**The trace identifies a run.** Each amplitude has its own recording with repeating pulse histories. At 43 kHz, the raw pre-pulse reference alone gave 93.7%. Subtracting it cancels stable offsets but cannot remove every trace of the operating state. Across all nine pairs the early contrasts averaged 85.8%, versus 87.2% before the pulse, 76.3% later and 50.9% in the early digital contrasts. The 17,947 test pulses are repeated observations. They cannot establish that the last pulse caused the discrimination, that arbitrary bits survive, or that chaos or extra transmitter gain was involved.

**Sensitivity.** Adding a synthetic one-pole decay to duplicate real late backgrounds yielded 50.0%, 82.8% and 95.4% mean accuracy at 0, 0.25 and 0.50 times background RMS separation. A signed linear readout gave 50.0%, 82.7% and 95.3%. A decisive experiment would randomize amplitude and sham pulses within each run after identical input histories and record the actual pump waveform alongside the light.

## Reproduce

Run `python verify.py` here for an offline replay with NumPy, pandas, SciPy and requests. It checks hashes, both panels, synthetic controls and an independent linear algebra implementation. For a raw replay, run `python archive.py pilot` then `python archive.py validation` to cache 747 MB under ignored `scratch/`, then `python verify.py --cache`. This also checks the integrals directly at 43 kHz. `python plot.py` redraws the figure with Matplotlib.

[Sources and license](sources.md) · [Frozen protocol](protocol.md) · [Source hashes](manifest.csv) · [Pilot lock](lock.json) · [Validation receipt](receipt.json) · [Scores](validation_scores.csv) · [Sensitivity](validation_sensitivity.csv)
