# A repeatable restriction on the phase increments of an astrophysical maser

## Question and ordering

Can a strong OH line hide a rule for the sequence of changes of the **received complex field phase**, after allowing for ordinary coherence from a narrow spectrum? This is distinct from [forecasting the phase of a spacecraft carrier](../return_phase/README.md) or [replaying a simulated control](../phase_window/README.md). I checked the repository, [W3(OH) spectroscopy](https://doi.org/10.1086/505420), [maser coherence experiments](https://arxiv.org/abs/1607.07938), [phase doubling](https://doi.org/10.1103/PhysRevLett.95.144101), [control of trajectories](https://doi.org/10.1103/PhysRevLett.73.1781) and [multivariate surrogate data](https://doi.org/10.1103/PhysRevLett.73.951). A narrow line can have strong phase memory without a symbol constraint. The new prediction is a nonuniform relationship between **successive phase increments** with individually dispersed increments, a stable expansion factor and a fixed angle on the second visit.

Before signal measurements I checked the [BL archive](https://seti.berkeley.edu/opendata/api/query-files?target=W3OH), range access and headers. Use [GUPPI raw](https://baseband.readthedocs.io/en/v4.3.0/guppi/) from GBT, MJD 58110, scan 59 as A, 61 as B. Use blocks 2 to 7 inclusive in file 0000 of nodes 02 and 03, avoiding recorder startup. These are two pointings at the same complex, 658 seconds apart. Fit only A and freeze the settings, code and training digests before requesting B payloads. Header probes are allowed. Keep every forecast, including failures. No matched OFF pointing is assumed.

## Selection

Use the four ground-state OH rest frequencies from Fish et al. Adopt a [system velocity](https://academic.oup.com/mnras/article/350/4/1253/985954) of −45 km/s LSRK. Estimate topocentric centres with the first-order Doppler correction for GBT at each start. The predicted frequencies use descending coarse channels and the signed raw complex FFT. In A pick the largest 11-bin centred mean summed power within ±30 kHz of each prediction, averaging nonoverlapping 16,384-sample spectra. Use the same frequency offset from the prediction in B. Report line-to-background contrasts in both visits, including weak windows. No B centring. Analyse an 11-bin band against two controls ±4 times the base step sampling frequency (about 45.78 kHz). Require at least 1.5 times the mean control power for that band in both visits before attributing a crossing to a line. Features in this direction alone cannot localize emission.

Mix at each selected frequency and the two controls. Average nonoverlapping groups of 256 complex voltages within each block. Test 1, 2, 4, 8 and 16 of those averages per step, aligned to the recorded block start. Retain the two linear polarizations separately. Do not join steps across blocks. Report ordinary first-order field coherence on each time scale and compare with the controls. This includes the response of the averaging filter.

## Rule and checks

Let d be the phase change between consecutive averaged complex values, in radians modulo 2π. Consider d(next) = g d + θ + innovation, with g in {−3, −2, 2, 3}. For example a controllable oscillator could put a fresh binary choice at ±π/4 in the innovation. This leaves an expected complex moment of magnitude 1/√2 if noiseless. An uncontrolled process could produce the same statistic.

Use M = mean exp(i [d(next) − g d]). For each A configuration set θ = arg M. Compare the projected score Re(M exp(−iθ)) with the same score on both control frequencies. Also require the absolute first and |g|-th circular moments of individual d to be small. Define the margin as the minimum of

* projected score minus 0.15,
* projected score minus the larger control projection minus 0.10,
* 0.25 minus the larger of the two individual moment magnitudes.

Per line keep the largest A margin over 40 configurations, breaking ties in ascending width, polarization and g order. Test that same choice and angle in B. Both margins must be nonnegative. As a conditional multiple-comparison check draw 199 B surrogates by applying independent uniform Fourier phase rotations to the complex base steps inside each original block. Share each rotation among the three bands and both polarizations of a line, preserving their spectra and cross spectra. Use independent rotations between the four lines. Compare each fixed B projection to the maximum of the four frozen forecasts in each replicate. Require it to exceed all 199 maxima as well. The reference assumes stationary random Fourier phases within blocks. It does not calibrate all possible interference or maser physics.

## Sensitivity

After scoring, superpose simulated complex emissions on the real central bands at the base-step output. Use steps of four averages (about 350 µs) on polarization zero, aligned to the blocks. Per trial set a fixed amplitude relative to the measured RMS complex amplitude of the uninjected four-step averages of that line and visit. Use θ = 0.71 rad, independent starts and binary choices, with g = ±2 at 1, 2 and 4 times RMS. At 4 times RMS also test a change of θ by π in B, independent uniform phases, a steady carrier and a message-free expanding process with small phase jitter. Keep backgrounds unchanged in the control bands. Use eight seeded repetitions per line for each case. Reselect all 40 settings in A each time, then count two-visit margin passes and recovery of the planted polarization, g and step. This measures the trajectory gate conditional on line acquisition, before the final surrogate veto. It bypasses antenna, digitization, frequency selection, propagation and most timing uncertainty. No population limit follows.
