# LHS 1817 changes color during its 7.44-hour orbit

**The 2010 infrared signal is consistent with the binary clock, and the observation schedule explains little of the excess.** Near the same orbital phase, LHS 1817 brightened by about 6% of its mean flux at 4.6 μm and 11% at 12 μm in March 2010. The 4.6 μm pattern returned six months later. It was much weaker in 2014–2024. The variation at 22 μm is uncertain because it was measured for only 1.12 days.

A simple change in the projected area of the star would leave the infrared color nearly constant. Instead, the ratio of the 12 and 4.6 μm fluxes varied by **6.1 ± 1.1%** of its mean. Changing only the area of a single 582 K emitter also fails to reproduce the variable component. The physical source of this chromatic variation remains open. These data offer no evidence of engineering.

![WISE orbital modulation, TESS optical curves, infrared color and the decline of the signal in later W2 observations](phase_check.png)

## Why this star?

The [nearby-star color study](../shortwave/hosts/findings.md) identified a red excess at LHS 1817, also known as G 249-36. Its 12 and 22 μm colors resemble a 582 K excess when compared with nearby M stars. That is a two-band color fit. [Winters et al. (2020)](https://arxiv.org/abs/2004.11225) measured the short orbit spectroscopically and found a double wave in MEarth photometry. [O’Brien et al. (2026)](https://doi.org/10.1093/mnras/stag1195) detected the white dwarf in ultraviolet data. This active system provides several natural routes to variability.

We tested whether a changing view of an ordinary photosphere, combined with uneven sampling, could create the red excess. We used the published spectroscopic period throughout. This was an exploratory follow-up of a selected source. We saw both 2010 campaigns before comparing their fits, so the cross-season prediction is retrospective.

## Single-exposure measurements

The [WISE data](wise.csv) come from the IRSA All-Sky four-band and three-band cryogenic single-exposure tables. W2, W3 and W4 denote 4.6, 12 and 22 μm. Each row below uses a sinusoid at the published orbital frequency. Semiamplitude means the fitted peak excursion from the phase average divided by that average. The peak errors here describe the fit only. The common ephemeris uncertainty is about 0.015 cycles in 2010.

| Campaign | Band | Frames / distinct scans | Semiamplitude | Peak phase | Weighted variance explained | Local shuffle p |
|---|---|---:|---:|---:|---:|---:|
| March 15–16, 2010 | W2 | 14 / 13 | 5.80 ± 0.91% | 0.932 ± 0.027 | 80% | 0.00140 |
| March 15–16, 2010 | W3 | 13 / 12 | 11.47 ± 1.26% | 0.971 ± 0.019 | 90% | 0.00010 |
| March 15–16, 2010 | W4 | 14 / 13 | 41.98 ± 14.32% | 0.954 ± 0.057 | 50% | 0.05660 |
| September 22–24, 2010 | W2 | 14 / 14 | 5.63 ± 0.65% | 0.959 ± 0.019 | 89% | 0.00005 |
| September 22–24, 2010 | W3 | 14 / 14 | 21.49 ± 8.66% | 0.928 ± 0.060 | 44% | 0.04915 |

- One March scan contains two frames about 11 seconds apart. We combined them with inverse-variance weights. One W3 measurement, scan 02777a, has reduced profile-fit χ² of 72.78 and fails the quality cut of five. Including it gives 8.0% at phase 0.018. Removing any one retained scan gives 10.7–12.3% in W3. The second campaign has much larger W3 errors.
- We used measured profile-fit counts and count errors, including the W4 exposure with signal-to-noise 1.5 whose published magnitude is an upper limit. We inferred each band and campaign's count-to-magnitude offset from detections above three times their errors. W4 gives 12.945 mag at one count. September had no W4 detector coverage. The 3.4 μm W1 profile fits give about 0.9% in both campaigns with large phase errors. W1 shows partial saturation and is a poor control for small changes.
- We fitted an intercept, cosine and sine by inverse variance. We expanded the parameter covariance by the reduced χ² whenever it exceeded one. Errors in the table are first-order propagated estimates. In each band we shuffled the observed flux and error pairs together among scan times 19,999 times. The last column gives (matches or exceedances + 1) / 20,000 for the improvement over a constant. This assumes exchangeable scans, an imperfect description of correlated detector effects. It does not account for initial selection of this star or all follow-up comparisons. W4 alone is inconclusive.

## Can sampling or the detector explain it?

**Orbital coverage.** The largest unsampled interval in March was 0.146 cycles for W3 and 0.135 for W4. We compared the weighted sample mean with the intercept of the fitted sinusoid. The schedule raises the mean by only 0.35% at W3 and 1.75% at W4. Even moving the sinusoid to the worst phase at the fitted amplitude would give shifts of at most 0.97% and 3.58%. Fitting a second harmonic gives actual shifts of 0.18% and 1.89%. These bounds apply to those smooth waveforms. Narrow unobserved dips remain possible.

The phase-averaged March fluxes are **26.9% and 44.9% above the adopted W3 and W4 photospheres**, respectively. The [reference colors](../shortwave/hosts/lhs_colors.csv) use 35 nearby M stars matched by Gaia color and anchored at the target's 2MASS Ks magnitude. The adopted W2, W3 and W4 photospheric magnitudes are 7.840, 7.711 and 7.541. Reference scatter is about 0.036, 0.044 and 0.101 mag before additional calibration or Ks errors. Absolute excesses depend on that reference. The single-exposure fit is separate from the catalog coadd and does not reconstruct the archive pipeline's exact weights. W1 values in the data tables use a nominal magnitude-eight scale.

**Cross-season prediction.** Transferring the March W2 fractional waveform to September, fitting only an overall scale, explains 86.2% of the later weighted variance. A once-per-day sinusoid explains 0.3%. Subtracting or adding one cycle per day to the orbital frequency gives −5.7% and −13.7%, respectively, meaning a constant predicts better. At W3 the orbital prediction explains 31.8% of the noisier September measurements. See [predictions](prediction.csv).

**An unresolved ambiguity.** The WISE scan spacing is close to 0.066155 days. A sinusoid at the scan frequency minus the orbital frequency predicts September W2 about equally well, explaining 87.7%. Frequencies separated from the binary clock by one cycle per 191.7-day gap also fit. WISE alone cannot identify a unique period. The independently known spectroscopic period and dense optical observations are why the orbital interpretation is plausible.

**Field and detector controls.** Five comparison stars within the field had clean AllWISE contamination flags and W2 magnitudes below 9.7. The largest fitted W2 semiamplitude among these controls in either 2010 campaign was 1.83%. Dividing each target scan by the median normalized flux of at least two other stars gave 6.01% and 6.07% in W2, and 11.73% in March W3. The bright comparison star at W2 = 7.53 mag gave 1.00% in March W2. The September W3 comparison stars were too noisy for useful normalization. The [differential measurements](differential.csv) use the same exposures as the main fit.

For March W3, leaving out one scan at a time gave a root mean square prediction error of 1.77 assigned errors for the orbital sinusoid, 4.68 for a constant, 4.85 for a linear detector-coordinate model, 10.45 for a quadratic surface and 5.10 for subpixel terms. Including a linear detector plane alongside the orbit leaves a 10.9% semiamplitude. Two catalog aperture sizes gave 10.68% and 10.58% at phases 0.965 and 0.967. The independent [image analysis](../shortwave/hosts/orbital_image.png) uses these same frames. None of these checks excludes every position-dependent artifact. See the [alternative fits](alternatives.csv) and [sensitivity tests](sensitivity.csv). Aperture comparisons include flagged points, and none of the W4 apertures in this check are fully clean.

## The variable spectrum

The March W3/W2 flux ratio changes with phase even after using only matching scans. Its fractional semiamplitude is 6.08 ± 1.09% with maximum at phase 0.003. A purely gray multiplicative change would divide out. Spot contrast and white-dwarf contributions can depend on wavelength. They require a more detailed model than a single changing projected area. See the [color fit](color_change.csv).

We also compared **the varying part alone** with the 582 K fit to the mean excess. In the 12 common March scans the first-harmonic semiamplitudes are 0.0590 and 0.1456 in units of the estimated W2 and W3 photospheric fluxes. Their ratio is **2.47**. Resampling paired scans together gives a central 95% interval of 1.89–3.52, conditional on the adopted photospheric colors. We retained 19,673 of 19,999 draws with at least six distinct scans.

A fixed-temperature emitter with changing area has the same color in its varying and mean components. Using the [band-integrated model](../infrared/model_colors.csv), the 582 K W3 minus W2 color is −2.44149 mag. The photospheric W3 minus W2 color is −0.129 mag. The predicted ratio in the same units is therefore 10 raised to −0.4 times the color difference, or **8.41**. A component with that color, scaled to the W3 modulation, leaves an unexplained W2 harmonic of 4.2% of the adopted photosphere. The [paired fit](spectrum.csv) permits a shared gray contribution as a separate illustration. Temperature changes, multiple emission components, spots, blending or nonthermal emission remain possible. This test places no unique physical temperature on the binary.

## What persisted in later observations?

**TESS.** We identified TIC 71038757 by position and proper motion and retrieved public two-minute [TESS light curves](https://archive.stsci.edu/missions-and-data/tess) for sectors 19, 20, 59 and 60. Sector 73 covered the coordinates but had no matching two-minute file in the queried archive path. Of 62,372 finite measurements with quality zero, 61,206 corrected-flux samples passed the trend and outlier cuts. Each sector was fitted separately with both orbital harmonics and a straight line in each two-day block. We iteratively excluded points beyond four robust deviations and sparse blocks of at most 300 samples. [Sector results](optical.csv) include simple aperture photometry, corrected flux and block-bootstrap errors from 1,999 draws. The estimated target fraction of aperture flux ranged from 0.72 to 0.84.

The corrected optical fundamental peaks near phase 0.04–0.05 in sectors 19–20 and 0.38–0.39 in 59–60. Its semiamplitude changes from 1.29–1.36% to 0.98–1.02%. The double wave stays near 0.44–0.47% with maxima near phases 0.25–0.28 and 0.75–0.78. The orbital model explains 91–95% of the detrended optical variance. The daily, daily-offset and scan-offset alternatives each explain less than 0.2%. A changing pattern of spots and a relatively steady ellipsoidal signal are plausible. TESS observed years after WISE. The MEarth photometry described by [Winters et al., section 4.2.1](https://arxiv.org/pdf/2004.11225#page=7) also begins after the two 2010 visits.

**NEOWISE.** Over 21 observing seasons in 2014–2024, 326 target W2 exposures provided 300 scans. Their [seasonal](seasons.csv) fundamental semiamplitudes had a median of 0.87% and a maximum of 2.55%. The early, stronger modulation did not recur at a comparable level in those windows. The later mission had no W3 or W4 data. Intermission photometric calibration makes the fractional modulation more useful here than differences in absolute mean W2.

Fitting both harmonics and averaging the complex coefficients equally across seasons gives a W2 double wave of 0.444%, peaking at phase 0.267 and again half a cycle later. The negative cosine coefficient is −0.434 ± 0.117%, using the scatter across seasons. Random rotations of each season's phase gave an equal or larger double-wave amplitude in about 1.0% of trials. This [exploratory coherence check](coherence.csv) assumes independent seasonal orientations. The size and phase agree with the optical double wave, which is an order of magnitude smaller than the 2010 W2 fundamental.

**Spitzer.** Fourteen 2.62-second MIPS 24 μm exposures on 2008 October 21 cover phases 0.1871–0.1897. The 28 MIPS 70 μm frames cover 0.1916–0.2038. The common ephemeris error is ±0.018 cycles. This [single short visit](spitzer.csv) cannot provide a phase average or establish that the object was in the same state as in 2010. The phase calculation uses the [frame manifest](../longwave/frames.csv), [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) and the [Spitzer position vectors](spitzer_vectors.csv), which give an approximately −44.8 second barycentric light-time correction.

## Interpretation and limits

A small, persistent double wave is compatible with ordinary tidal distortion. That signal alone cannot account for either the mean red excess or the much stronger, color-dependent variability in 2010. [Harrison and Campbell (2015)](https://doi.org/10.1088/0067-0049/219/2/32) found orbitally modulated infrared emission in highly magnetic accreting white-dwarf binaries called polars. Cyclotron emission is a natural analogue worth testing. This analysis does not establish a magnetic white dwarf, accretion or cyclotron emission in LHS 1817. Simultaneous optical and mid-infrared observations covering several orbits with finer time sampling, together with polarimetry, would help distinguish these possibilities.

## Times and reproduction

[Winters et al., Table 5](https://arxiv.org/pdf/2004.11225#page=15) gives P = 0.30992678 ± 0.00000048 d and inferior-conjunction T₀ = BJD 2458357.72859 ± 0.00029. We use phase = ((BJD − T₀) / P) modulo one, interpreting BJD on the TDB scale. Assuming independent errors and a constant period, the phase uncertainty is the quadrature sum of σ(T₀)/P and |BJD − T₀| σ(P)/P². The same ephemeris error is shared by nearby measurements. We had no fitted epoch-period covariance. The geocentric WISE approximation to the spacecraft position contributes under 0.03 seconds of additional light time. TESS times already use BJD TDB. The [time conversion](orbit.py) treats WISE MJD as UTC, converts to TDB and projects Earth's barycentric position along the target direction.

The [retrieval manifest](archive.csv) provides query URLs and hashes. [IRSA WISE documentation](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/faq.html) describes the single-exposure data. The position at 2016.0 is (91.3751525°, +60.8194011°) with proper motion (+290.189, −788.782) mas/yr in RA cos Dec and Dec. We accepted positions within 1.5 arcsec of the motion track, nonzero frame quality, no moving-object flag and clean contamination and Moon flags in the band used. The profile χ² limits are five for cryogenic WISE and ten for NEOWISE. The 2010 field query requires W2 brighter than 10.2 mag, safely below the brightness of this target. The five references are J060449.25+605019.6, J060607.87+604609.9, J060516.71+604409.8, J060532.58+604026.4 and J060602.46+605732.0, in that order. The first two were also used for NEOWISE. Seasons are separated by gaps longer than ten days.

Run these commands in this directory with the [repository environment](../requirements.txt). The initial requests transfer about 8 MB. Raw files stay in the local scratch directory. The optional Spitzer calculation reads the neighboring longwave frame manifest. The model-color comparison uses the neighboring infrared table. All remaining analysis uses files from this directory.

~~~sh
python retrieve.py
python wise.py
python optical.py
python validation.py
python later.py
python spectrum.py
python spitzer.py
python figure.py
python checks.py
~~~

The figure can also be regenerated offline from the committed measurements. Live catalog response headers and inventories can change the raw hashes. All telescope measurements came from public archives.
