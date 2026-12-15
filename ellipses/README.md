# Eccentric Doppler tracks for two transiting planets

**Use the eclipse-anchored ellipse for GJ 436 b. Treat K2-18 b as a test of two specific orbits.** At the selected observation epochs the original circular prediction misses the nominal ellipse by over one HARPS resolution element on 130 of 135 nights for GJ 436 b and 88 of 102 nights for K2-18 b. For the latter, two published orbital shapes also disagree by more than this on 91 nights.

This is a calibration and sensitivity analysis. It uses **no search spectra, line candidates or line-search scores**. It cannot establish that an emitter exists. The [fixed design](protocol.md) explains the choices for a later search.

![Model velocities, observed epochs and discrepancies from circular tracks](tracks.png)

## What changes on the observed nights?

The comparison uses the [original orbit parameters](../doppler/orbits.csv) and [observation metadata](../doppler/selection.csv). The original formula is `kp × sin(2π(t − pl_tranmid)/pl_orbper)`. The updated circular benchmark sets only eccentricity to zero in the new physical model. One resolution element at R = 115,000 is 2.607 km/s. All differences below are absolute values in km/s.

| Primary ellipse compared with | Nights | Median | 90th percentile | Maximum | Over one element |
|---|---:|---:|---:|---:|---:|
| GJ 436 b, original circle | 135 | 20.90 | 48.61 | 59.53 | 130 |
| GJ 436 b, updated circle | 135 | 20.14 | 48.13 | 54.06 | 129 |
| K2-18 b, original circle | 102 | 6.58 | 12.91 | 13.66 | 88 |
| K2-18 b, updated circle | 102 | 5.84 | 12.90 | 13.97 | 87 |
| K2-18 b, Sarkis ellipse | 102 | 6.80 | 15.13 | 17.42 | 91 |

Allowing one constant offset in wavelength leaves 28.33 and 7.85 km/s RMS scatter against the original circles. Replacing just the clock of the primary ellipse with the original period and epoch changes the prediction by at most 8.43 and 0.13 km/s, respectively. Eccentricity and apsidal orientation drive the larger discrepancies. The early and late halves retain the same qualitative mismatch, with 63/67 and 67/68 nights beyond one element for GJ 436 b and 46/51 and 42/51 for K2-18 b. See [all selected epochs](tracks.csv) and [split comparisons](comparison.csv).

**Illustrative line loss.** Give each observation equal weight and assume a persistent unresolved Gaussian of unit instantaneous peak, FWHM = c/R. Integrate its moving profile at 11 Gauss–Legendre times per exposure. Shift each exposure by the template midpoint velocity and take the largest mean profile height on a 0.05 km/s grid of common wavelength offsets, including zero. With the primary ellipse as simulated truth, the original circle recovers 10.9% of the peak for GJ 436 b and 23.5% for K2-18 b. The correct ellipses recover 87.2% and 99.9%. For K2-18 b, using one ellipse when the other is true recovers only 26.4%. These are [synthetic profile heights](recovery.csv). They do not model throughput, noise, interpolation, rotational broadening, tellurics, visibility, line variability or the detection statistic.

Motion during a GJ 436 b exposure spans a median 1.78 km/s and a maximum 5.34 km/s. It exceeds one element on 37 nights. The mean velocity differs from the midpoint by at most 0.022 km/s, yet a narrow line still broadens. Model the entire exposure profile when possible. For K2-18 b the median and maximum spans are 0.13 and 0.25 km/s.

## Using the model

From the repository root, with NumPy installed,

```python
from ellipses.velocity import velocity_kms

v = velocity_kms("GJ 436 b", [2454873.015821, 2454874.56934])
v2 = velocity_kms("K2-18 b", 2457725.5519781564)
v2_alt = velocity_kms("K2-18 b", 2457725.5519781564, model="sarkis")
```

Input is scalar or array **BJD TDB** in days. Output is **km/s, positive for recession**, defaulting to planet minus star. For wavelengths already referred to the host star, use that default. For velocities relative to the isolated pair barycenter, use `frame="planet"`. Neither option adds the system velocity or an observatory correction. Use the actual photon-weighted midpoint when available. The model describes a source sharing the planet's bulk velocity. A moon, a surface transmitter on a rotating body and reflected starlight may require different models.

### Orbital convention

Use a line-of-sight coordinate positive away from the observer. The argument in the stellar RV expression is ω★. In the **same coordinates** the planet has ωp = ω★ + 180° modulo 360°. With true anomaly ν, inferior conjunction is near ν + ωp = 270°, equivalently ν + ω★ = 90°. A transit code taking positive planet z **toward** the observer can use the same numerical ω as the stellar RV expression. This accounts for a common 180° ambiguity. See the [batman conjunction calculation](https://github.com/lkreidberg/batman/blob/master/batman/transitmodel.py) and [RadVel orbit conversion](https://radvel.readthedocs.io/en/latest/_modules/radvel/orbit.html).

1. Convert ν₀ = π/2 − ω★ to eccentric anomaly E₀ and then mean anomaly M₀ = E₀ − e sin E₀. The time anchor is inferior conjunction.
2. Solve E − e sin E = M₀ + 2π(t − Tc)/P and convert E to ν.
3. With F = cos(ν + ω★) + e cos ω★, the stellar reflex is +K★ F and the relative velocity is −Krel F. In the circular limit this gives +Krel sin(2π(t − Tc)/P).
4. Compute Krel = [2π G(M★ + Mp)/P]^(1/3) sin i / √(1 − e²) using seconds and the nominal solar mass parameter. The small mass ratio follows from Mp/M★ = K★/(Krel − K★) in consistent units. This avoids combining a published physical semimajor axis with a different assumed stellar mass.

| Model | P (days) | Tc (BJD TDB) | e | ω★ | ωp, away axis | i | Krel (km/s) | v at Tc (km/s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GJ 436 b | 2.643897528 | 2454873.015821 | 0.1634 | 327.31° | 147.31° | 86.87° | 118.624 | −16.313 |
| K2-18 b | 32.940045 | 2457725.551978 | 0.0925 | −9.462° | 170.538° | 89.5785° | 50.734 | −4.629 |
| K2-18 b, Sarkis | same | same | 0.20 | −5.730° | 174.270° | same | 51.558 | −10.260 |

### Primary sources and uncertainty

**GJ 436 b.** [Mukherjee et al. (2025), Section 3.1 and Table 2](https://arxiv.org/pdf/2502.17418#page=19) fit two MIRI eclipses with orbital priors. Their 1σ errors are 0.000000120 d in P, 0.000041 d in Tc, 0.0027 in e, 1.54° in ω and 0.04° in i. [Rosenthal et al. (2021), Table 2, hip57087](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/255/8) give 0.441 ± 0.009 solar masses. [Lanotte et al. (2014), Table 3 in the preprint](https://arxiv.org/pdf/1409.4038#page=9) give K★ = 17.59 ± 0.25 m/s.

The predicted eclipse phase is 0.587610, compared with the MIRI value 0.58759 ± 0.00010. Using the rounded orbital values places the model eclipse 5.3 s later than the tabulated 2454874.56934 BJD TDB. The local transit at cycle 2045 agrees to within one second. These are consistency checks on the same fit. The earlier [Knutson et al. (2011)](https://doi.org/10.1088/0004-637X/735/1/27) Spitzer phase of 0.58672 ± 0.00017, corrected for 28 s light travel, is about 203 s earlier. The two timing results differ beyond their quoted formal errors. These data alone cannot identify the cause. Applying the earlier Lanotte timing and shape at the same host mass moves the velocities by at most 0.84 km/s. The [Im et al. (2026), Table 1](https://arxiv.org/pdf/2604.09834#page=3) RV-only solution gives a less precise transit epoch and a different phase, with up to 7.25 km/s change. It lacks the direct eclipse constraint. Neither historical alternative was added to the GJ search.

Because e and ω are coupled by eclipse timing, varying e by ±0.0027 at fixed model eclipse phase and solving for ω on the observed branch changes speeds by at most 0.71 km/s. Varying the phase alone by 0.00010 at fixed e gives at most 0.10 km/s. The quoted mass error gives at most 0.93 km/s. A separate [Turtelboom et al. (2026), Table 4](https://arxiv.org/pdf/2607.02833#page=14) mass of 0.42 ± 0.02 solar masses shifts the track by up to 2.18 km/s.

**K2-18 b.** [Cloutier et al. (2019), Table 3](https://arxiv.org/pdf/1810.04731#page=13) fit two planets and correlated activity with HARPS and CARMENES. Their h = √e cos ω = 0.30 (+0.11, −0.24) and k = √e sin ω = −0.05 (+0.26, −0.25) give the nominal shape via e = h² + k² and ω = atan2(k,h). Transforming separate point estimates does not yield a joint posterior mode or a measured eccentricity of that precision. They give K★ = 2.75 ± 0.43 m/s and adopt i = 89.5785° (+0.0079°, −0.0088°). [Benneke et al. (2019), Table 2](https://arxiv.org/pdf/1909.04642#page=4) report P = 32.940045 ± 0.000010 d and Tc = 2457725.551189 (+0.000067, −0.000068) **BJD UTC**. The conversion adds 68.18 s. Use 0.44 ± 0.02 solar masses from [Turtelboom et al. (2026), Table 4](https://arxiv.org/pdf/2607.02833#page=15). Using the older Cloutier mass of 0.495 instead changes velocities by up to 2.22 km/s.

The alternative [Sarkis et al. (2018), Table 3](https://arxiv.org/pdf/1805.00830#page=14) one-planet fit gives e = 0.20 ± 0.08, ω = −0.10 (+0.81, −0.59) **radians** and K★ = 3.55 (+0.57, −0.58) m/s. Its shape is applied with the same photometric clock and updated host mass. Moving just one of the primary h or k coordinates to a quoted endpoint can move the track by 6.59–13.33 km/s at the worst epochs. [All perturbations](sensitivity.csv) are sensitivity tests, with no assumed joint posterior. An absence of a line on these two tracks would leave a large range of orbits untested.

## Checks with published stellar velocities

[Four public tables](rv_sources.csv) yield 680 RV measurements. A weighted regression fits a free signed stellar amplitude for each fixed shape and separate offsets for equipment changes. The K2-18 fits also use a sine and cosine at 8.997 d for planet c. The uncertainties below are day-clustered standard errors, with a 2 m/s quadrature floor in the regression weights. No points were removed. All residual columns below use fixed published amplitudes and refit only nuisance terms. For the last column the stellar argument is shifted by 180° and the transit epoch kept fixed.

| Host and instrument | N | Fitted stellar K (m/s) | Weighted RMS (m/s) | Reversed RV sign | Wrong ω |
|---|---:|---:|---:|---:|---:|
| GJ 436, [HARPS](https://arxiv.org/pdf/1409.4038#page=20) | 171 | +17.50 ± 0.21 | 1.70 | 22.57 | 7.17 |
| GJ 436, [HIRES](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/255/8) | 345 | +17.46 ± 0.55 | 4.03 | 23.57 | 7.04 |
| K2-18, [HARPS](https://doi.org/10.26093/cds/vizier.36210049) | 106 | +3.26 ± 0.48 | 3.68 | 5.70 | 3.83 |
| K2-18, [CARMENES](https://arxiv.org/pdf/1805.00830#page=24) | 58 | +3.45 ± 0.75 | 3.59 | 5.35 | 3.72 |

The stellar sign is consistent across four samples. The two K2-18 ellipses give very similar weighted RMS with free amplitude, 3.664 and 3.663 m/s for HARPS, 3.561 and 3.511 m/s for CARMENES. The [full regression results](rv_check.csv) are descriptive. Published RVs overlap the orbit fits and some selected exposures. They check the implementation independently of the line search. They do not supply a blind replication or a full treatment of correlated activity.

**Time checks.** Approximate BJD TDB midpoints use ESO start MJD UTC plus half the exposure, the catalog coordinates, La Silla and Astropy's built-in barycentric correction. For the published HARPS tables, [nearest matches within 300 s](clock_check.csv) give 113 unique matches to GJ 436 and 101 to K2-18. The median signed published-minus-computed difference is +0.11 and −69.72 s. The latter is consistent in scale with UTC versus TDB, though exposure weighting and unspecified time standards can also contribute. Lanotte BJD TT is converted explicitly. Unqualified published BJD labels are retained as printed for the stellar sign check. The largest resulting change in predicted planet velocity among the matched epochs is 0.39 and 0.015 km/s.

The [geometry tests](checks.csv) use the derivative of projected position to check the velocity and minimize sky separation to assess the conjunction approximation. The largest sampled velocity change from adopting exact minimum separation is 0.079 km/s for GJ 436 b and under 0.001 km/s for K2-18 b. Including differential photon travel relative to transit changes the primary predictions by at most 0.114 and 0.018 km/s. The baseline uses neither correction. These are static two-body models without orbital precession or transit-time variations.

## Reproduce

Run from this directory. The velocity module and its tests only need NumPy. The analysis additionally requires pandas, SciPy, Astropy, Matplotlib, Requests and Poppler's `pdftotext` on PATH.

```sh
python -m unittest -v test_velocity
python compare.py
python rv_check.py
```

The first two commands run offline with the two repository metadata files. The last downloads two small arXiv PDFs and two VizieR tables into ignored `scratch/` and extracts just the published time, RV and error values for the regression. [Source digests](rv_sources.csv) cover the normalized numerical triples. Comparison of the ellipses and the original circles, reporting and any downstream template trials should retain the [fixed protocol](protocol.md).
