# Geometry and propagation assumptions

## Station and event references

[The protocol](protocol.md) distinguishes three quantities. The first is a calculated separation between straight rays leaving the source. The second is the spatial covariance of propagation gains under specific models. The third is a comparison of observed intensity decisions. The last two have different units, averaging and noise.

* **PSR J0953+0755 (B0950+08).** [Dawson et al., section 2](https://arxiv.org/abs/2201.05763) identify the observation on 2019 September 25. The first [Parkes PX500 recording](https://doi.org/10.25919/5da6f31a8ac95) gives RA 09h53m09.300s, Dec +07°55′35.700″, 1,369 MHz center and 256 MHz bandwidth. The header sample clock starts at MJD 58751 plus 7,410 s UTC. We project the whole [1,071.251456 s recording](../parkes_count/survey.md) with 20 s extra on each side because the paper, date label and sample clock disagree by up to 19 s. The exact epoch of each plotted pulse is unnecessary here. [Brisken et al.](https://arxiv.org/pdf/astro-ph/0204105) report a VLBA parallax distance of 262 ± 5 pc. The 1,241–1,497 MHz Parkes band lies inside the nominal FAST band. The published amplitudes integrate different bands.
* **FRB 20220912A.** [Hewitt et al., Table 1 and section 3](https://arxiv.org/pdf/2308.12118) give the Nançay topocentric infinite-frequency peak time of B2, MJD 59884.83394049601 on 2022 November 1, and simultaneous recording at Westerbork RT-1. We allow ±2 s for this projection, including the subsecond difference to a radio-frequency arrival. The [EVN position](https://doi.org/10.1093/mnras/stae632) rounds to 23h09m04.8988s, +48°42′23.91″. We use the [DSA host association](https://arxiv.org/abs/2211.09049), redshift 0.0771, and the 362.4 Mpc luminosity distance adopted by Hewitt et al. The ±5% distance variation is a stress test. The 1,271 MHz reference is the center of the original Westerbork band. The [paired analysis](../two_sites/implementation.md) uses channel centers in 1,240–1,332 MHz.

| Reference point | Earth-fixed X, Y, Z in metres | Source |
|---|---|---|
| Parkes | −4554231.6, 2816759.1, −3454036.1 | PX500 file `t190925_020311.sf`, `ANT_X/Y/Z` |
| FAST | −1668557.207, 5506838.527, 2744934.966 | [Qian & Yue, reflector center](https://arxiv.org/abs/2012.08359) |
| Nançay | 4324165.81, 165927.11, 4670132.83 | [PINT timing catalog](https://github.com/nanograv/PINT/blob/master/src/pint/data/runtime/observatories.json), `nancay` |
| Westerbork | 3828445.659, 445223.6, 5064921.5677 | Same catalog, `wsrt` |

The two European positions also agree with the [TEMPO2 entries used by LAL](https://lscsoft.docs.ligo.org/lalsuite/dev/lalpulsar/ssbtodetector_8c_source.html). We only have an array reference for the [roughly 2.7 km Westerbork array](https://www.astron.nl/wp-content/uploads/2021/01/50_Years_Westerbork_Radio_Observatory.pdf). The 3.5 km combined allowance covers use of that reference for RT-1 and uncertainty in the Nançay reference. We allow 0.5 km for the Parkes and FAST pair. These are engineering margins, without a survey of the instantaneous phase centers.

### Projection

For Earth-fixed station difference $`\mathbf B`$ and source unit vector $`\mathbf n(t)`$, the sky-plane length is $`B_\perp=|\mathbf B\times\mathbf n|`$. We rotate the J2000 direction with ERFA `c2t06a` (IAU 2006/2000A), using TT = UTC + 69.184 s for both epochs, UT1 ≈ UTC and zero polar motion. A sampling step of at most 1 s leaves at most 0.5 s to the nearest grid point. A rotation changes the projected length by at most the chord times the rotation angle. Pad both extrema by the site margin plus the chord times $`30'' + 1.5\,\mathrm{s}\times 7.30\times10^{-5}\,\mathrm{rad/s}`$, converting the arcseconds to radians. This covers 1 s for UT1 and a 30 arcsec allowance for annual aberration, proper motion, polar motion and other pointing approximations. Cap the result by the padded chord. These are conditional envelopes, not astrometric error estimates.

| Pair | Reference chord | Sampled projection | Padded projection | Maximum geometric delay from padded chord |
|---|---:|---:|---:|---:|
| Parkes–FAST | 7,347.85 km | 6,943.9–7,039.1 km | 6,941.5–7,041.6 km | 24.52 ms |
| Nançay–WSRT | 692.53 km | 692.4949–692.4957 km | 688.8–696.1 km | 2.33 ms |

The nominal absolute plane-wave delay $`|\mathbf B\cdot\mathbf n|/c`$ is 7.53 ms at the pulsar scan midpoint and about 24 µs at B2. The latter is especially sensitive to the assumed dish reference. The [65.899 ms registration](../two_sites/corrected_registration.csv) includes file origins and processing conventions. It cannot be a geometric delay between these sites.

## Steering at the source

For a flat expanding universe, two rays arriving at transverse separation $`B_\perp`$ depart at angular separation $`\delta=B_\perp/D_M`$, with $`D_M=D_L/(1+z)=(1+z)D_A`$ from [Hogg, sections 5–7](https://arxiv.org/abs/astro-ph/9905116). Equivalently, trace straight rays in comoving coordinates with today's scale factor one. The emitted wavelength is $`\lambda_e=\lambda_{\rm obs}/(1+z)`$. For the pulsar take all distances equal and $`z=0`$. Even using the padded chords and shortest assumed distances, the separations are below $`9.27\times10^{-13}`$ and $`7.06\times10^{-20}`$ radians respectively.

Consider ideal coherent focusing on the first site. After removing the spherical phase for that focus, the differential phase across a uniformly illuminated circular aperture of diameter $`L`$ is a linear ramp to paraxial accuracy. Integrating it over the disk gives the relative power at the other site and the first null diameter

```math
P = \left[\frac{2J_1(x)}{x}\right]^2,\quad
x = \frac{\pi L\delta}{\lambda_e},\qquad
L_0 = 1.21967\frac{\lambda_e}{\delta}
    = 1.21967\frac{\lambda_{\rm obs}D_A}{B_\perp}.
```

This assumes exact range focusing. Substituting these extreme sizes into an unfocused far-field antenna model would violate its distance criterion. The model omits intervening lenses, scattering, motion during propagation, phase control errors and receiver aperture averaging. A phased array can place a null by other means, potentially sacrificing on-axis gain. These sizes characterize one beam shape and pointing, not universal minimum transmitter dimensions.

| Pair | Central $`L_0`$ | Loss $`1-P`$, 1 km | One Earth diameter | One AU |
|---|---:|---:|---:|---:|
| Parkes–FAST | 2.064 AU | 3.85 × 10⁻¹⁷ | 6.25 × 10⁻⁹ | 0.607 |
| Nançay–WSRT | 129.77 pc | 2.29 × 10⁻³¹ | 3.72 × 10⁻²³ | 5.12 × 10⁻¹⁵ |

Tiny losses use the series $`x^2/4-5x^4/192`$ to avoid cancellation. The [summary ranges](README.md) vary the frequency, distance and padded projected baseline together.

## B2 under a single Galactic screen

[Hewitt et al.](https://arxiv.org/pdf/2308.12118) measured a 300 ± 30 kHz decorrelation bandwidth at 1.271 GHz with 62.5 kHz Westerbork channels. [Wu et al., Fig. 6](https://arxiv.org/abs/2304.14697) considered 0.3, 1.3 and 2.9 kpc Galactic screens in their analysis of the scintillation arc. These are scenarios. The arc alone does not uniquely fix the distance or rule out host scattering.

Take a distant point source, a single local thin screen at distance $`d`$, and a circular Gaussian angular brightness with variance $`\sigma^2`$ per axis. The geometric delay $`d|\boldsymbol\theta|^2/(2c)`$ then has an exponential distribution with mean $`\tau=d\sigma^2/c=1/(2\pi\Delta\nu_d)`$, about 0.53 µs. Average the ray phase factor over the image, after removing the direct geometric phase. For frequency offset $`f`$ use one reference wavenumber $`k`$ across the band.

```math
a=(k B_\perp)^2 c\tau/d,\quad u=2\pi f\tau,\qquad
\Gamma(B_\perp,f)=
\left\langle e^{i k\mathbf B_\perp\cdot\boldsymbol\theta+i u|\boldsymbol\theta|^2/(2\sigma^2)}\right\rangle
=\frac{\exp[-a/(2(1-iu))]}{1-iu}.
```

Here $`\sqrt a`$ is the angularly weighted rms of the **ray phase ramp**. It is not a measured receiver phase jitter. For zero-mean circular complex Gaussian propagation gains in saturated scintillation, Gaussian fourth-moment factorization gives the covariance of intensities in units of mean intensity squared, $`C_B(f)=|\Gamma|^2=\exp[-a/(1+u^2)]/(1+u^2)`$. See [Johnson & Gwinn](https://arxiv.org/abs/1304.0803) for the distinction between random gains, intrinsic noise and receiver noise.

For equal flat rectangular bands of width $`W`$, integrate over all channel pairs. Define $`V_B=2W^{-2}\int_0^W(W-f)C_B(f)\,df`$. The correlation is $`V_B/V_0`$. The rms site difference divided by the common mean is $`\sqrt{2(V_0-V_B)}`$. The zero-width limit uses $`C_B(0)`$ directly.

| Screen | Ray rms (rad) | Field coherence at zero offset | Narrowband intensity correlation | Difference rms, narrow | 4 MHz | 92 MHz |
|---|---:|---:|---:|---:|---:|---:|
| 300 pc | 0.0765 | 0.99708 | 0.99417 | 10.80% | 3.62% | 0.77% |
| 1,300 pc | 0.0367 | 0.99933 | 0.99865 | 5.19% | 1.74% | 0.37% |
| 2,900 pc | 0.0246 | 0.99970 | 0.99940 | 3.48% | 1.16% | 0.25% |
| 10 pc stress case | 0.419 | 0.91604 | 0.83913 | 56.72% | 19.20% | 4.10% |

The circular model stays above 0.9934 for the three literature scenarios when varying baseline and decorrelation bandwidth over the stated ranges. A 3:1 Gaussian axial ratio at fixed mean delay multiplies the phase variance by 1.8 or 0.2 along the principal axes. At 300 pc this gives 0.9895–0.9988 at zero frequency offset. This sensitivity calculation holds the mean delay fixed. An elliptical image changes the bandwidth-to-delay conversion as well. The 10 pc case illustrates how a nearby screen can change the conclusion.

The 92 MHz integral is an illustration of bandwidth averaging under a flat source spectrum, identical filters and a locally stationary scattering law. The two products have different channelization and noise weighting. A single bright burst gives no ensemble of independent screens, and the scintillation cannot be treated as a fresh draw every 16 µs. At even 100 km/s a frozen pattern moves only 1.6 km in the 16 ms evaluation window, compared with about 9,060 km for the shortest nominal $`1/e`$ intensity coherence scale. Changing spectral weights within a burst can still change its integrated profile.

## Pulsar in weak scattering

[Smirnova et al.](https://arxiv.org/abs/1402.6346) found weak scintillation at 324 MHz in 2012, with model screens 4.4–16.4 and 26–170 pc away. The observer-plane Fresnel scale $`r_F=\sqrt{\lambda d/[2\pi(1-d/D)]}`$ at 1,369 MHz spans 69,374–137,168 and 176,188–721,565 km. A screen sees only $`(1-d/D)B_\perp`$ of the station separation. Using the observer-plane scale accounts for that factor.

For a **single illustrative screen** let $`q`$ be the rms phase difference over its observer-plane Fresnel scale at 324 MHz. Assume a power-law phase structure function of index $`\alpha`$ and phase proportional to wavelength for the same plasma. Then

```math
\sqrt{D_\phi(B_\perp,1369)} =
q\frac{324}{1369}
\left(\frac{B_\perp}{r_F(324)}\right)^{\alpha/2}.
```

With $`q=0.1,0.3`$ rad and $`\alpha=1,5/3`$, the rms phase increment is 0.00027–0.0157 rad across the four screen endpoints. In linear weak scattering the phase-to-fractional-intensity power filter is $`4\sin^2(\kappa^2 r_F^2/2)\le4`$ in observer-plane spatial frequency coordinates ([Rickett et al., Appendix A](https://doi.org/10.1086/308637)). The nonnegative structure-function integrand therefore gives $`\sqrt{D_I}\le2\sqrt{D_\phi}`$, at most about 3.15% for these single-screen illustrations. We chose the phase normalizations for sensitivity. We have no measured phase strength for the 2019 scan, and the calculation neither combines the layers nor constrains the actual gain differences.

## Observational comparison

[The paired pulse scores](../paired_pulses/scores.csv) and [single decisions](../paired_pulses/single.csv) retain flagged samples. In sections B and C respectively, identical brightest positions occurred in 154/162 and 155/162 blocks, and median bits agreed on 1,288/1,300 and 1,286/1,300 rotations. A different constant positive gain at each site preserves order within a block. A fixed median trained earlier is also sensitive to slow gain changes. The plots contain no common calibrated electric field or per-site narrowband gain series.

For B2 let $`u,v`$ be the [eligible low-band curvature vectors](../two_sites/corrected_slots.csv) at Nançay and Westerbork. Each uses weights $`(1,-1,-1,1)`$ over four 16 µs bins with local off-burst normalization. Fit $`g=\max(0,u^\top v/u^\top u)`$ and report $`\|v-gu\|/\|v\|`$. The fit uses the same slots as the residual, so it describes how well even the best single scale works on this sample.

| Westerbork shift | Same sign, all | Same sign, strong at Nançay | Relative residual |
|---|---:|---:|---:|
| Registered | 125/233 | 35/67 | 0.877 |
| −16 µs | 118/233 | 30/67 | 1.000 |
| +16 µs | 120/233 | 42/67 | 0.985 |
| −40 ms | 111/233 | 33/67 | 1.000 |

The registration peak correlation of 0.985 was fitted over 33 bins and the surrounding groups were excluded. The [gain-one copy experiment](../two_sites/replay.md) gave 495/670 sign matches on the Nançay-only strong mask. Its ten residuals here are 0.681–0.844. The real burst falls outside those ten examples. Copies include Nançay receiver noise, use one fitted gain and reuse one template. This is a diagnostic of a restrictive waveform model. The residual includes noise and cannot be equated to an rms difference of propagation gains.

A spatial attribution would need independent station voltages or short-gated, calibrated visibilities across matched fine channels, off-pulse controls, geometric and dispersive phase removal, and repeated measurements over changing baseline orientations. [Simard et al.](https://arxiv.org/abs/1810.07231) measured seconds of scintillation-pattern lag across terrestrial baselines on a different pulsar. A moving plasma pattern supplies an ordinary spatial explanation even after pulse times agree.
