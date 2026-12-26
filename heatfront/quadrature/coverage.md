# How little cool surface would work?

With two cool temperatures, **the light and its position can agree in all five TESS visits**. We use 2,600 and 3,000 K patches on the red dwarf. Each patch type keeps one mean covering fraction as its longitudinal pattern changes. The model fits only the first harmonic of light and its moment along the camera direction.

| Spectrum and detector assumptions | 8,000 K flare | 12,000 K flare |
|---|---:|---:|
| Flat band, blackbodies | 35.6% | 44.7% |
| TESS v2, PHOENIX with limb darkening | 18.9% | 23.3% |
| Same contrast, mean spectrum matched to Gaia | 31.1–31.5% | 35.5–35.9% |

The first two rows are [minimum common areas](coverage.csv) in the specific dipole models at the measured central values. The last gives [feasible examples](empirical.csv) under three extrapolations of the Gaia spectrum. More flexible maps, a different spectrum of the double wave or a nonlinear camera response can change the answer. These are illustrative fits to existing data, without independent predictive power for spot area.

## Why the measured spectrum matters

The unspotted 3,200 K [PHOENIX model](../../tides/models.csv) and [cool regions](../../tides/cool_models.csv) use log g = 5. Their combined photon wavelengths average 846–847 nm once spotted, against 863–864 nm from [Gaia XP](atmospheres.md). We [required](robustness_plan.md) the disk-averaged spectrum to match the observed red dwarf at every wavelength. At each trial coverage we multiplied the synthetic component intensities by the same wavelength-dependent ratio of observed to model disk flux, preserving relative contrasts. We used 2 nm bins before interpolation and recalculated the dipole moments and reference color. The solution uses more cool area and covers at most 56% of the star locally. The Gaia measurement comes from different epochs.

## Sensitivity

* For each PHOENIX case, all 2,048 [resamples](boot.csv) of two-day blocks across five visits gave physical solutions. The central 95% of the resulting areas spanned 17.3–22.8% and 21.5–28.0%. The flare positions, spectral and orbit models stayed fixed. The ranges measure sensitivity to the sampled days, with no allowance for model error.
* [Omitting one complete flare](delete.csv) at a time in the four sectors with at least two gave 18.8–19.7% and 23.2–24.2%. Shifting the double-wave reference by ±5 nm moves the range for two PHOENIX temperatures to 18–26%. Adding a 2,800 K population changes the unshifted solutions by less than 0.01 percentage point.
* The original PHOENIX examples give 3,154 and 3,142 K effective temperatures. Preserving the luminosity of a 3,220 K sphere of radius 0.29 solar radii would require 0.302 and 0.305 solar radii, compared with the [rotation-based estimate](../../tides/findings.md) of 0.329 ± 0.015.

## Calculation

For each patch type j, use a coverage aⱼ + uⱼ·n on the spherical surface at direction n. The vectors lie in the equatorial plane and may differ between visits. Every local coverage lies between zero and one if

~~~text
|uⱼ| ≤ aⱼ        and        |Σ uⱼ| ≤ 1 − Σ aⱼ.
~~~

The measured cosine and sine of the brightness and their two moment coefficients give four constraints in each visit. Multiplication by the mean light makes all four linear in the unknowns, even when recalculating the velocity signal of the mean spotted star. The [intensity integrals](basis.csv) contain ordinary disk terms weighted by μ dμ and the dipole terms by μ² sin i dμ, with μ the cosine of the viewing angle. The latter follows because the azimuthal average of n is μ times the direction to the observer. We integrate linearly interpolated intensity times each power of μ by two-point Gaussian quadrature between angular samples. The factor 2/3 for isotropic emission is the ratio of these two μ integrals.

For each norm constraint project the vector onto 256 equally spaced directions. Constraining each projection by the radius relaxes the problem, giving a lower bound. Multiply the allowed radii by cos(π/256) for feasible [upper-bound examples](maps.csv). An intermediate direction is then at most π/256 from a tested direction. We check the true norms, the sector-by-sector light and moment predictions and the nesting with a 64-sided calculation. These are numerical bounds subject to the solver tolerances.

[Plan](atmosphere_plan.md) · [Code](coverage.py) · [Calibration checks](robustness.py) · [Offline checks](../verify.py)
