# A reflected radio pulse from the companion of J1719−1438?

**No extra profile distortion at the orbital turns.** A reflected copy would have been hard to see even if it delivered as much pulsed flux as the direct beam. The signal has a changing path length. Summing many rotations at the direct pulse period smears the copy.

![How much echo power survives orbital motion, with measured profile mismatch ranks in two radio bands](reflector.png)

## Measurements

The [companion](https://arxiv.org/abs/1108.5201) completes an orbit in 2.18 hours. We used 25,556 channel fit summaries in 474 integrations of the 5.79 ms pulsar, selecting 26 sessions covering one of two turning points in the path length. Each test compares the median reduced χ² of the closest integration with others in the same session. Larger values mean a worse fit. Two neighboring exposure windows both included one turn by a few seconds. We kept the closer center as [planned](plan.md).

| Green Bank receiver | Turns | Worse than neighbors | Median χ² change | One-sided p |
|---|---:|---:|---:|---:|
| 820 MHz | 12 | 31/65 | 0.000 | 0.622 |
| L band | 14 | 29/84 | −0.010 | 0.962 |

Neither band reached 0.01. This held at the front and back of the orbit separately and for ±30 s center shifts. Neither beat both shifted clocks. The [signal-to-noise control](results.csv) was higher in 55–65% of comparisons. The rank reference assumes exchangeable observations within a session. Interference, scintillation and varying quality of short subintegrations can change the ranks.

## How much echo survives?

We folded the two standard profiles through the moving path for 16 [inclinations](geometry.csv), with a nominal 1.4-solar-mass pulsar. The path can change by up to 530 km/s. The simulations keep a median **3.4% and 4.0%** of echo profile power in the selected exposures, versus roughly 0.003% in neighboring integrations. Here power means squared profile amplitude after removal of the mean. This loss of pulse contrast does not measure the total reflected energy.

We refit one template to the sum of the direct beam and simulated echo. We then added a model for the resulting fit error to the channel statistics. At a redirected-to-direct flux ratio of 1, **0/128** [trials](recovery.csv) passed in both bands. At 3 the count was 2/128. At 10, 30 and 100 each gave 128/128. A ratio of 30 with the wrong orbital phase gave 0/128. These are sensitivity checks, conditional on surviving detection, the assumed relation between S/N and χ², and an echo with the ordinary pulse shape. Bright copies could have changed the template itself.

### Scale of an ideal relay

With a point source illuminating an effective area A as strongly toward the companion as toward Earth, a lossless reradiating aperture of the same area would have gain 4πA/λ². At separation a this gives an ideal flux ratio (A/(λa))². For a ≈ 661,400 km and ten times the direct flux, the equivalent circular [diameters](apertures.csv) are about 31 km and 23 km. This estimate assumes coherent collection across the aperture, correction for wavefront curvature and tracking of the outgoing beam. Illumination is unknown, and a resolved source, a diffuse reflector, changing viewing geometry or plasma scattering could greatly reduce the gain. We cannot constrain the companion's actual reflectivity.

## Reproduce

Run `python signal_model.py && python search.py && python verify.py && python figure.py` from this directory. `signal_model.py` uses 131,072 midpoint samples per integration and a phase histogram with linear interpolation and its Fourier correction. A fourfold numerical refinement left all detection counts unchanged. [Verification](verify.py) independently evaluates 768 complex coefficients by direct integration and 24 template fits in the time domain. Maximum absolute differences were 6.4 × 10⁻⁷ and 4.7 × 10⁻⁸. It recounts all rank tails by inclusion–exclusion.

The [reduced measurements](measurements.npz) retain the two standard Stokes I profiles, timing elements and paired χ² and S/N flags, indexed by [integration](integrations.csv.gz). `python reduce.py` rebuilds them from the [NANOGrav 15-year timing release v2.1.0](https://doi.org/10.5281/zenodo.16051178) (639 MB, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [Agazie et al.](https://doi.org/10.3847/2041-8213/acda9a)).
