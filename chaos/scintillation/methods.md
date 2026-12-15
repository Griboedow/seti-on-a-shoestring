# Data and interpretation

## Archive and sampling

Stefan Osłowski and Mark A. Walker published the two Arecibo dynamic spectra in their [H-FISTA data release](https://doi.org/10.5281/zenodo.7007226), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The plots and numerical products here are derived from those spectra. For prior analyses see [Walker et al.](https://academic.oup.com/mnras/article/388/3/1214/955837), [Osłowski and Walker §§4.2–4.3](https://arxiv.org/pdf/2211.11129) and the [theory of parabolic arcs](https://arxiv.org/abs/astro-ph/0407072). We use the observed FITS files only. The original measurements themselves are public and previously analysed. The holdout applies to our particular complex predictions.

| Quantity | B0834+06 / J0837+0610 | B1937+21 / J1939+2134 |
|---|---:|---:|
| Epoch (MJD) | 53009 | 53873 |
| Centre, bandwidth (MHz) | 321.0, 1.562624 | 428, 3.555 |
| Channels × spectra | 1024 × 270 | 4096 × 487 |
| Time per spectrum | 10 s | 15 s |
| Early window A | 1340 s | 3150 s |
| Each later window B, C | 680 s | 1680 s |
| Native delay bin | 0.640 µs | 0.281 µs |
| Delay Nyquist limit | 327.65 µs | 576.09 µs |
| Doppler limits | ±50 mHz | ±33.33 mHz |

For B0834+06 we use the header's 1526 Hz channel increment. Its signed bandwidth and increment have opposite signs. Signed Doppler and phase errors are in file order using positive delay. Reversing the frequency direction changes the physical interpretation of the signs. For B1937+21 the archive header supplies array shape and type only. Scales are approximate, taken from the paper. We skip the central 53 rows to bracket its reported 285 s gap. We keep the original absolute time indices and make no phase fit across the gap. A, B and C are separate segments of one visit per source. Only [the eight listed ranges](A_ranges.csv) including the [four later ranges](BC_ranges.csv) were needed, 15,332,992 bytes. Full-file MD5 values in [the input table](inputs.json) are archive metadata. We checked the SHA-256 digests of the ranges actually used.

## Geometry versus phase

An interference maximum locates a **difference** in group delay and phase rate between paths. Delay is the slope of phase with radio frequency divided by 2π. Doppler is its slope with time divided by 2π. The power distribution can delineate a thin, persistent parabolic arc while its individual complex contributions change. The plotted circles mark the brightest fringe in each delay band, independently of the arc estimate. They were not forced onto the fitted curve.

Each window is normalized separately. [Quality counts](quality.csv) record masked and clipped pixels. The separable Hann taper has unit sum in each dimension. For a fitted coordinate (d, f) in A Fourier bins, the kernel is exp[−2πi (d x + f y)]. Here x is channel position relative to band centre divided by channel count and y is absolute row index relative to the centre of A divided by the length of A. A positive real coefficient after rotation by minus the measured A phase indicates transfer. The table column `rate_mhz` uses **millihertz**. The quantity called visibility is twice the coefficient magnitude in normalized power. It is not a calibrated field-amplitude ratio.

The [early search](forecasts.csv) evaluated 160,800 and 1,050,042 oversampled points before local refinement. Adjacent grid points are correlated. The [first lock](selection.json) covers the plan, archive reader and input metadata. The [second](forecast_lock.json) records the receiver, early measurements, curvature scan and predictions before fetching B and C. These local hashes check consistency. They are not independent timestamps.

The [ridge statistic](ridge.csv) is the exponential of the mean log ratio of two-branch power on a parabola to displaced power. It uses the nearest native Doppler bins. The [101 curvature candidates](curvature_A.csv) have different numbers of valid delay bins. The best curve is a descriptive estimate only, particularly on the denser source. In the 119 µs case the observed fringe period is about 70 s. Ideal 10 s by 1526 Hz rectangular averaging retains about 92% of its sinusoidal contrast. Under a nondispersive approximation, 14.3 mHz at 321 MHz corresponds to an apparent delay change of about 0.12 µs across 2700 s. A plasma screen can also impose dispersive phase, and the effective delay need not follow that simple law.

The [transfer table](fringes.csv) reports all A and held-out coefficients. The phase reference comparison translates the time and frequency origin of each later interval, propagating the same shift to all three forecasts from that source. This preserves amplitudes and a common phase-plane shift. It is conditional on the actual A selection and later strengths. It compares a different summary from the threshold screen, specifically the maximum across the six forecasts of their weaker B/C in-phase projection in local rms units. It is not a physical scattering simulation or a transmission probability. Controls at nearby frequencies and the opposite rate can themselves contain natural power. No independent blank-sky beam accompanies these files. Instrumental beating cannot be excluded.

## Switch and control model

The [receiver](receiver.py) demodulates each frequency row against the fixed fringe model and averages coherently over a six- or eight-row symbol. It reports the real part of the mean squared complex symbol amplitude divided by the mean power. A symmetric ± pair can approach one even when the ordinary mean cancels. A steady path can also approach one, so the two signs must both occur repeatedly. Ordinary beating, changing illumination or superposed paths can mimic reversals. The steady and signed tests can both pass on a short injected record because tapering and finite symbol balance leave a residual average.

The [injections](inject.py) add a plane sinusoid of fixed contrast against each row's mean on top of the measured data. A is unmodulated. The bit sequences, clock origin and phase are fixed, the signs are roughly balanced, and the receiver reselects the whole middle delay band. The 10%, 30% and 60% levels are intensity-ripple amplitudes relative to the row mean **after integration**. They are not transmitter power fractions. Under the ideal two-beam law V = 2r/(1+r²), 30% visibility would correspond to field ratio r ≈ 0.154 before additional losses. The test does not model loss of coherence within a sample, unknown symbol times or propagation through another screen. A steady added fringe passed the steady test in both windows at the two high contrasts on both sources. A static bandpass ripple with changing gain passed neither screen. One sign realization per source is reused at all strengths.

## Reproduce

Use the [repository environment](../../requirements.txt). Run `python verify.py` offline to check the selections, manifest bounds, control amplitudes, held-out decisions, empirical phase comparison and injection tables. To reproduce the measurements in a working copy, run the following in order. Only the two archive commands need a network connection when the ignored cache is empty. The last command checks all downloaded hashes and recomputes the two curvature searches, six acquisition fits, twelve later projections, map and all injected controls.

```sh
python archive.py A
python receiver.py train
python archive.py BC
python receiver.py test
python inject.py
python plot.py --raw
python verify.py --raw
```
