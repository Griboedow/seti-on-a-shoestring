# How far ahead can we predict a received radio phase?

A carrier in a Green Bank recording pointed at Voyager 1 retained a predictable phase over tens of milliseconds. On previously unused samples we recovered **64 of 64 synthetic phase signs** even though every instantaneous power was identical before and after the change. The signs were introduced here. We decoded no spacecraft telemetry.

[Berkeley's original exercise](https://seti.berkeley.edu/listen/data.html) describes measuring the coherent downlink and its frequency drift. Our [prediction](protocol.md) concerned the subsequent phase error and what survives a conversion to intensity. This is a feasibility control using a known engineered source. We have no simultaneous direction check or independent identification of the selected line.

## Prediction on later voltages

The fit used 2.819 seconds. We then applied it unchanged to the next 2.819 seconds. Each step averages 64,512 complex samples over 22.020096 ms after removing the fitted carrier phase. A lag prediction starts at a measured late phase and adds the frozen carrier evolution. A cosine score of one means perfect phase agreement. Uniform random phase differences have expected score zero.

| Steps ahead | Time (ms) | Pairs | Mean cosine | RMS error (rad) | Best of 32 nearby tones |
|---:|---:|---:|---:|---:|---:|
| 1 | 22 | 127 | 0.924 | 0.400 | 0.153 |
| 2 | 44 | 126 | 0.934 | 0.370 | 0.139 |
| 4 | 88 | 124 | 0.930 | 0.382 | 0.140 |
| 8 | 176 | 120 | 0.924 | 0.400 | 0.134 |
| 16 | 352 | 112 | 0.909 | 0.435 | 0.135 |
| 32 | 705 | 96 | 0.856 | 0.552 | 0.178 |
| 64 | 1,409 | 64 | 0.564 | 1.004 | 0.211 |

The primary one-step score cleared 0.5 and all 32 controls. A separate **absolute forecast** used no late phase as an anchor. Its mean cosine over all 128 steps was only 0.559 with RMS error 1.014 rad. In [lags.csv](lags.csv) the zero row denotes this absolute test. The phase errors had circular mean −0.860 rad and concentration 0.857. Accumulated fit error, propagation, clocks and receiver noise all enter these numbers. The pairs overlap. This short run cannot measure a general coherence time or a Lyapunov exponent.

The reference tones were spaced by 16 cycles per step (about 727 Hz) out to ±11.63 kHz. Their RMS complex amplitude was 0.165 digitizer units. Mean step power at the line was 10.08 times mean reference power, including noise. The squared amplitude of the mean complex phasor was 7.02 times that same **per-step** reference power. Neither ratio is a calibrated source flux.

## Information lost in power

In each disjoint pair we multiplied the second step by a balanced random sign. The decoder takes the sign of the real part of the second corrected phasor times the conjugate of the first. A sign of −1 adds π radians. Both signs leave |z|² unchanged, so the step powers contain no information about the applied sign. Always guessing +1 gives 32/64. With the raw cache available the verifier also applies the signs **before averaging**, checks every modified voltage power and reproduces the same projected phasors. The modification rotates the noise along with the signal. It does not simulate transmission through a noisy channel. A spectral power product formed across a sign boundary could show a change.

We applied the same fit and decoder to 48 steps (1.057 s) from HIP 113357, choosing the same digital channel and polarization on a different date and receiver band. Mean one-step cosine was −0.089, power ratio 1.07 and decoded signs 11/24. This is an unrelated background check. It cannot establish sky localization or exclude emissions from that star. Neither test establishes a chaotic generator.

## Observations and reproduction

The [public archive](https://seti.berkeley.edu/opendata/) lists [Voyager 1](https://storage.googleapis.com/gbt_guppi/blc3_guppi_57386_VOYAGER1_0004.0000.raw) and [HIP 113357](https://storage.googleapis.com/gbt_guppi/blc3_guppi_57388_HIP113357_0010.0000.raw). These links point to 16.9 GB files. The scripts use only 91,166,208 unique bytes in 82 ranges. See [training](training.csv) and [validation](validation.csv) for inclusive offsets, ETags, SHA-256 digests and header packet indices. A channel number of −1 identifies a header. The ETags identify the full remote objects. Only the individual slices were hashed locally.

In these two [GUPPI recordings](https://baseband.readthedocs.io/en/v4.3.0/guppi/) each block has a 6,400-byte header followed by 64 sequential channels. Each channel holds 516,608 signed 8-bit I/Q pairs for each of two polarizations at 2.9296875 Msamples/s. The Voyager blocks repeat 512 samples at each join. We verified exact equality, including across the split, and discarded each block's tail before any fit. Thus the last downloaded training block contains duplicate bytes from the next block that contribute **only** on the evaluation side. The HIP observation has no overlap.

[Acquisition](forecast.json) used four possible channels in the first two blocks. Channel 57 and polarization 0 won. The strongest summed spectral peak was 104 times its channel mean. The other three peaks were 13–15 times their means. Calibration on blocks 0–15 gave +291,358.295 Hz in signed baseband at 1.409286 s and a slope of +0.06979 Hz/s. The starting phase in the file is expressed relative to the acquisition mixer at that anchor. We make no absolute sky frequency claim. We recorded the [forecast lock](lock.json) before requesting blocks 16–31. These hashes are a local reproducibility check with no outside timestamp.

With Python, NumPy, SciPy and requests, run in this directory.

```sh
python verify.py
```

This checks the lock, ranges, projection order, [scores](results.csv) and lag curves from the included [complex projections](projections.csv) offline. With a complete local cache it also reprojects the late voltages and checks their digests. To repeat from the archive, run the following in a disposable copy. The test command regenerates the validation files.

```sh
python run.py train
python run.py test
python verify.py
```

The train command checks an existing forecast and preserves it. Keep the two stages in order for the overlap check. Raw slices stay in the ignored scratch directory.
