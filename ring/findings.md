# LHS 1817 • can an ordinary dust ring explain the excess?

**Yes, as a colour and energy model.** The binary orbit predicts a stability scale near **0.0207 AU**. At that distance exposed grey grains would reprocess about **0.51%** of the starlight. Fixing their area from W3 alone predicts W4 = **7.095** and W2 = **7.800**, close to the observed 7.089 and 7.777. The colour uncertainty is much larger than the apparent radius match. The measurements neither resolve a ring nor establish that the extra light belongs to this system.

The [Spitzer predictions](predictions.md) were [published](https://github.com/Griboedow/seti-on-a-shoestring/commit/16f942a) before the modeler received the photometry. The image analyst had seen raw pixel values and kept them separate. The primary total flux predictions are **10.76 mJy at 23.68 µm** with a grey ring and **7.20 mJy** from the stars alone. That comparison tests whether the excess persists at a different epoch. W4 influenced the initial hypothesis, so predicting W4 from W3 here is an internal check.

**Subsequent check.** The [2008 Spitzer measurement](../longwave/findings.md) gave 8.22 ± 0.64 mJy. The constant ring predicts 10.69 mJy on the instrument's calibration scale, about 2.1 combined uncertainty scales higher. The observation samples one orbital phase.

![Binary stability, likelihoods, predicted WISE colours and model spectra](ring.png)

## From a spectroscopic orbit to a radius

LHS 1817 is G 249-36, Gaia EDR3 1005873614080407296, at 16.28 pc. [Winters et al. (2020), Table 5 and §4.2.1](https://doi.org/10.3847/1538-3881/ab8d31) give a period of 0.30992678 ± 0.00000048 d, eccentricity 0.0063 ± 0.0031 and spectroscopic mass function 0.06321 ± 0.00048 solar masses. Ellipsoidal light changes and rotational broadening gave differing white dwarf (WD) mass estimates of 1.03 and 0.64 solar masses. Starspots can affect the first method. The latter assumes aligned spin and gives a different inclination.

[O'Brien et al. (2026), Table 3](https://arxiv.org/abs/2607.11320) report direct UV detection of the WD. We use the newer M-star mass 0.27 ± 0.01 solar masses, luminosity 0.0080 ± 0.0002 solar luminosities and temperature 3220 ± 67 K. We cover the published 0.50–1.11 solar mass WD bracket uniformly. This deliberately simple weighting describes sensitivity to an uncertain companion mass. It is not a measured mass distribution. We linearly interpolate the WD gravity in log units and temperature across 0.50, 0.60 and 1.11 solar masses, using log g = 7.87, 8.00, 8.80 in cgs and 6200, 6300, 7200 K. The middle mass is a modelling choice. The radius follows from gravity and mass. Direct WD light accounts for about 0.3–0.4% of the stellar light in each WISE band used here.

Kepler's law gives the relative semimajor axis a. We infer inclination from the mass function and evaluate the [Quarles et al. (2018) numerical stability grid](https://arxiv.org/abs/1802.08868) at eccentricity e and mass fraction μ = M star / total mass. The grid measures the smallest initially circular, coplanar prograde radius where all sampled launch phases survive. We interpolate the [authors' archived table](https://github.com/saturnaxis/CBP_stability/blob/cfc30980a0189a082b8ee0f244c388aeb6f789de/a_crit.txt) bilinearly. [Holman & Wiegert (1999), equations 1 and 3](https://arxiv.org/abs/astro-ph/9809315) supply an alternative empirical fit and the circumstellar estimates.

| WD mass, solar | Inclination | a, AU | Quarles limit, AU | Holman–Wiegert, AU | Predicted W4 at Quarles limit |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 42.0° | 0.00822 | 0.01869 | 0.02006 | 7.109 |
| 0.64 | 35.8° | 0.00869 | 0.01967 | 0.02083 | 7.102 |
| 1.03 | 27.4° | 0.00978 | 0.02184 | 0.02213 | 7.088 |
| 1.11 | 26.4° | 0.00998 | 0.02218 | 0.02233 | 7.085 |

For 32,768 draws the numerical limit is **0.02067 AU** (0.01939–0.02175). Intervals here span the 16th and 84th percentiles. The analytic fit gives 0.02146 AU (0.02061–0.02209). Setting e to zero gives 0.02041 AU. Using the older M-star mass of 0.29 solar masses gives 0.02083 AU. We draw the measured e cos ω and e sin ω independently, respectively −0.0002 ± 0.0033 and 0.0053 ± 0.0032. The remaining quoted errors are independent Gaussian approximations. The stellar luminosity is used directly to avoid counting its radius and temperature errors twice.

**Independent dynamics check.** [dynamics.py](dynamics.py) integrates 2,944 massless particles per run for up to 2,000 binary periods, with eccentric motion of the stars calculated analytically. It samples 16 evenly spaced azimuths at each of 46 radii for four WD masses. We count a loss if the barycentric radius leaves 1–8 a at checks every eight steps. This measures departure from a compact circumbinary orbit. It does not imply a collision or escape to infinity. The first radius retaining all phases was 2.24–2.28 a at 128 steps per period. Halving the time resolution changed that boundary by at most 0.02 a. The largest difference from the published grid was 0.018 a. The [simulation table](dynamics.csv) also shows isolated survivors inside the boundary. This short integration spans only 1.7 years. Gas, grain collisions, radiation forces, forced eccentricity and different orbital planes can change a physical disc edge.

## What the infrared colours constrain

The [input catalogue](../shortwave/hosts/scores.csv) contains Gaia, 2MASS and AllWISE measurements. Ks = 8.176 ± 0.016 anchors the empirical M-star template. We exclude the target, require a primary control with W2 fainter than 7 and W2 error below 0.06 mag, and select the 35 nearest Gaia BP−RP colours. The median Ks−W2, Ks−W3 and Ks−W4 colours are 0.336, 0.465 and 0.635. The source has [AllWISE flags](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) `hh00`. W2 can suffer halo contamination and is a secondary check. W3 and W4 have no such flag. The epochs of Ks and WISE differ, and stellar variability or a background source can affect these residuals.

| Band | Observed mag | M template before WD correction | Adopted scatter | Grey prediction minus observed, mag |
|---|---:|---:|---:|---:|
| W2 | 7.777 | 7.840 | 0.039 | +0.022 (−0.012 to +0.057) |
| W3 | 7.437 | 7.711 | 0.044 | 0 by construction |
| W4 | 7.089 | 7.541 | 0.112 | +0.009 (−0.109 to +0.124) |

We adopt the larger of 1.4826 times the median absolute deviation and the quadrature sum of catalogue errors, Ks error and a 0.03 mag floor. A shared covariance term includes Ks variance plus the residual W2–W3 covariance of controls, bounded by the floor variance. This approximation gives conservative W2−W3 scatter compared with the controls. Diagonal errors and matches by absolute G or G−Ks are also tested.

[physical.py](physical.py) integrates Planck radiance and emissivity over [WISE photon responses](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html) and the [2MASS Ks response](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks) relative to [CALSPEC Vega](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). For each band the empirical stellar flux ratio to Ks multiplies the observed Ks flux **after** subtracting the WD and grain contributions to Ks. We then add those two components in the band itself. The free W3 area therefore corrects for contamination of the anchor.

With two bands only, the net excess W3−W4 colour is 0.81 mag (0.44–1.14). A single grey temperature gives **579 K** (430–1007) and a point-source equilibrium distance **0.0209 AU** (0.0069–0.0379). In 4.1% of valid draws the colour is hotter than the 2600 K grid maximum and is clipped there. The broad range includes radii where a stable ring is implausible. It describes the information in the colour alone.

For a ring we average emission at 24 azimuths, allowing for the M star's substantial motion about the barycentre. At each azimuth we solve

$$
16\pi\sigma T^4 \langle Q\rangle_T =
\sum_i L_i\langle Q\rangle_{T_i}/d_i^2 .
$$

Here d is the instantaneous distance to each star, Q is the grain absorption efficiency and angle brackets denote a Planck mean. This assumes exposed grains with rapid thermal response and isotropic reradiation. At the numerical limit the typical range around the ring is **508–708 K**. A static grey point source at the barycentre would miss this spread. We use a circular binary for the mean spectrum and the measured eccentricity in a separate phase check.

### Is the close match unusual?

Let q be the emitting radius divided by the numerical stability limit. [inference.py](inference.py) integrates the errors in W3 over a flat prior in its true magnitude, with 12 Gauss–Hermite nodes. Conditional Gaussian residuals in the other bands account for the shared covariance. We average over 512 binary draws per radius. Repeating selected points with 3,072 different draws changed log likelihood by less than 0.003. All comparisons are conditional on a W3 residual and the chosen photosphere.

* W3 and W4 alone give their maximum near q = 1.02. The likelihood at q = 2 is still 50% of peak. A fixed edge fits only **1.20 times** better than the average over log-uniform q from 1 to 2.
* Adding W2 moves the unconstrained maximum to q = 0.75, inside the nominal boundary. The edge retains **84%** of peak likelihood and q = 2 retains **24%**. Conditional on log-uniform q from 1 to 18, the median is 1.37 (1.09–1.99), with only 32% of the weight within 20% of the edge. The fixed edge to mean likelihood ratio for q from 1 to 2 rises to 1.62.
* In 120,000 simulations at a representative 0.64 solar mass WD, we fix true W3 at its measured value and draw true grey radii log-uniformly between 1 and 2 times the limit. After correlated colour noise and an approximate original excess cut, **18.5%** would recover a W3–W4 radius within 20% of the edge. Even when all the true rings sit exactly there, only **23.9%** recover that close. The corresponding chance for radii from 1 to 5 is **9.0%**. The cut requires W3 excess ≥0.15 and W4 excess ≥0.333 mag. It approximates the local thresholds without repeating the full survey. These are illustrative conditional frequencies. The star and the coincidence were selected after looking at the data, so they cannot supply a discovery p-value.

## Energy budget and alternatives

At the numerical limit the W3 normalization requires a total projected grain area **5.39 × 10¹⁷ m²** (4.39–6.45 × 10¹⁷), equivalent to a circle of radius 0.60 solar radii. The total emitting surface of spherical grains is four times their projected area. Their bolometric luminosity is **0.51%** (0.42–0.60%) of both stars together. A perfectly absorbing structure would have to cover at least roughly that fraction of the illuminating sky in the point-source approximation. A hypothetical annulus of width 0.1 r would have a normal geometrical optical depth near 0.09. Radial optical depth also depends on thickness. Mutual shadowing would invalidate the optically thin normalization.

If the particles were all 10 µm spheres of density 3 g/cm³, the emitting mass would be about 2 × 10¹⁶ kg. The [single-grain Poynting–Robertson estimate](https://arxiv.org/abs/2007.01313), 4πρs c²r²/(3L) for unit radiation efficiency, is about 1,100 years. This central-source estimate motivates a replenishment question. Collisions, winds, binary torques, larger grains and optical depth could dominate. The colour fit does not demonstrate long-term survival.

* **Around the WD only.** At the outer circumstellar stability estimate of 0.00335 AU the other star still heats exposed grains. A representative temperature range is 798–1106 K. W3 normalization gives W2 = 7.748, W4 = 7.189 and a luminosity fraction of 1.18%. These colours remain plausible. A width of 0.1 r gives optical depth about 1.36, so a narrow optically thin ring would be inconsistent with that area.
* **Around the M star only.** The stellar radius fills about 81% of the estimated 0.00164 AU orbital limit. Even the outermost exposed grey grains reach about 2056 K, or 2181 K after allowing for the star's angular size. They would supply about 16% of the observed Ks light, require an 11% luminosity fraction and predict W2 about 0.10 mag too bright. This simple configuration is strained. Shielding or a different geometry changes the calculation.
* **Non-grey grains.** For Q = min[1, (λ₀/λ)^β], the three-band likelihood peaks near q = 3.03 for λ₀ = 10 µm and β = 1, and q = 3.55 for 2 µm and β = 1. The 2 µm, β = 2 illustration peaks much farther out near q = 37. These toy emissivities give lower peak likelihood than grey grains and demonstrate how strongly the radius depends on emissivity. The plotted curves are normalized separately. They do not measure material composition.
* **Stellar and instrumental systematics.** A pure Planck stellar continuum at the published luminosity and temperature would move the inferred point radius to 0.053 AU, but misses Ks by 0.22 mag. Empirical stellar controls are preferable. Stretching the W4 response by 3.3% following [Brown et al. (2014)](https://arxiv.org/abs/1411.5444) leaves the three-band relative likelihood at the edge at 0.82. The alternative colour matches give 0.83–0.93. These checks do not exclude an unresolved background source, activity, gas emission or calibration errors.

## Tests outside the original fit

At 5 µm a W3-normalized grey ensemble at the edge predicts **5.64 mJy of extra light** (4.62–6.76), versus 1.85 mJy at twice the radius and 12.48 mJy near the WD. The [wavelength table](spectra.csv) contains additional monochromatic predictions above the stellar continuum. The [prospective MIPS table](predictions.csv) instead includes total fluxes. The [MIPS handbook](https://irsa.ipac.caltech.edu/data/SPITZER/docs/mips/mipsinstrumenthandbook/51/) gives 24 µm colour factors of 0.983–0.992 for 500–1000 K, so for the primary grey model the monochromatic approximation matters less than the stellar uncertainty.

A phase-mixed circular ring has constant total flux when a circular binary rotates. The measured eccentricity introduces only about **0.16, 0.21 and 0.14 millimagnitudes** between periastron and apastron in total W2, W3 and W4 light in this model. A much stronger modulation would require some other contribution, such as a varying stellar photosphere, asymmetry or occultation. No specific magnetic mechanism is inferred.

## Reproduction

Run in this directory using Python with NumPy, pandas, SciPy, Astropy, requests and Matplotlib. The first run downloads only missing response, Vega and orbital grid data, verifying SHA-256 digests in [inputs.py](inputs.py). The shared [catalogue](../shortwave/hosts/scores.csv) and [earlier colour fit](../shortwave/hosts/lhs_summary.json) are versioned inputs. The direct integrations are the slowest step.

```sh
python predict.py
python dynamics.py
python inference.py
python checks.py
python figure.py
```

[summary.json](summary.json) records the inputs, controls, sensitivity cases and conditional frequencies. [curves.csv](curves.csv) gives the radius grid and log likelihoods up to a common normalization within a given error model. [checks.json](checks.json) includes the numerical, phase and stellar checks. The extra-emission hypotheses are conditional physical models. The evidence supports an ordinary thermal explanation as a viable possibility and provides no independent evidence of technology.
