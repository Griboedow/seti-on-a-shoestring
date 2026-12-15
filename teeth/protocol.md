# Can a clock survive a change of colour and a change of night?

One moving optical line can be overwhelmed by noise. A source containing many faint, equally spaced frequencies could put a little power into thousands of them. A single frequency spacing then predicts **where the pattern will fall in a distant part of the spectrum**. If the light comes from a planet, the entire pattern must also follow its velocity on different nights.

A periodic intensity spectrum can arise from regularly spaced narrow lines or interference between time-delayed copies of a pulse. Its Fourier phase describes the position of the spectral pattern. It is not a measurement of electromagnetic phase or a direct observation of pulses. Neither regularity nor a moving spectral feature by itself implies engineering.

[Past claims](https://arxiv.org/abs/1610.03031) of spectral periodicity motivate caution. [Independent follow-up](https://arxiv.org/abs/1812.02258) did not reproduce them and [stellar absorption patterns](https://arxiv.org/abs/1901.00523) can themselves produce periodic structure. HARPS has even used a [terrestrial laser frequency comb](https://www.eso.org/sci/activities/instcomm/harps_lfc.html) for calibration. We will use the simultaneous reference fibre in an observation of HD 75289 as a known technological control. Its spectrum and headers have been checked for format and coverage. We will examine whether light from the calibration source appears in the stellar fibre.

## Fixed inputs

Use the [1,190 stellar spectra](../doppler/manifest.csv), chronological halves, stationarity subtraction, exposure smearing and 16 planet velocity curves from the [moving-line search](../doppler/findings.md). We have seen those single-line results in both halves. The statistic here was specified before computing spectral periodicities. This is a new test on previously analysed data. The [73 other nights](../repeat/manifest.csv) at GJ 1214 are outside this search.

Use two disjoint ranges, 5000–5750 and 6000–6800 Å in barycentric air wavelengths, retaining the existing masks. Convert to vacuum frequency using the [Ciddor dispersion formula used by SDSS](https://www.sdss4.org/dr16/spectro/spectro_basics). Interpolate the filtered residuals onto a uniform 1 GHz grid, zeroing missing or masked samples. Measure both Fourier phases relative to 520 THz. A common absolute frequency origin is essential. Normalizing at each band's own midpoint would discard the prediction of the phase difference.

## Discovery

1. Examine delays from 5 to 62.5 ps on the Fourier grid of 2²⁰ samples at 1 GHz, equivalent to spacings of about 16–200 GHz. This scale is chosen for the resolving power of HARPS. Much finer structure is smeared. A constant systemic velocity is absorbed into the searched spacing and phase.
2. Rotate the measured Fourier component of each exposure into the moving frame. For a receding planet of velocity v, multiply the received frequency by exp(v/c). Account for the shift of the common phase origin. Interpolate complex Fourier amplitudes and verify against direct summation. Combine nights with the same weight after the existing exposure filter. Standardize the real and imaginary amplitudes together in local delay blocks using the median modulus divided by √(2 log 2).
3. At each delay take the phase of the sum of the two standardized complex amplitudes. Project each band onto this phase. Rank by the **smaller** projection, to require agreement in both colours. Freeze the three highest peaks per orbit, separated by at least 0.1 ps. Publish the exact delay indices and phases for all 48 predictions before computing the later periodicity spectra.

## Confirmation

Keep the delay, phase and orbital law fixed. Test the smaller of the two later projections against (i) all delays on the same grid at the same fixed phase and (ii) 19,999 assignments of the observed velocities to different nights. Keep the two bands together, with each exposure's own noise and broadening. Reuse its original delay-block scale during permutations. Require positive projections in both bands and the **larger** upper rank fraction times 48 at most 0.05. Shifts of a fraction of a Fourier bin are prohibited.

For each prediction compare the same phase and delay at zero, reversed and observatory velocity. Require the predicted trajectory to score above all three controls. Report concentration in particular nights, velocity sampling, calibration overlap and sensitivity to spectral masks for any survivor. A repeating artifact, alias or molecular pattern can follow an apparent velocity by chance. The null calculations are conditional on the adopted motion and the same spectrograph.

Measure sensitivity with artificial combs of known spacing and offset at several brightnesses. Include the frequency and phase search in the calibration, and distinguish repeating a known pattern from finding an unknown one. Use the actual reference fibre to test the absolute frequency convention independently. Report leakage into the science fibre separately.
