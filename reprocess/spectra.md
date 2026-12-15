# Mon-1144 | Fast hydrogen-emitting gas during the optical dip

**There was strong broad Hα emission during the dip. The preselected observation did not meet the criterion for an unusually enhanced episode.** Its combined wings ranked fourth of 18 usable dates. The continuum-scaled line proxy ranked second of six. The [plan](spectral_plan.md), published at acf2196 before opening the spectra, required a top-two result for the combined wings and first place for the proxy. This was a targeted check of a [single, non-repeating infrared coincidence](README.md) selected after inspecting the photometry.

![Timing of the spectrum relative to the optical trough and infrared rise, the broad Hα wings and the six continuum-scaled line estimates](spectrum.png)

## What was observed at the same time?

The [selected GIRAFFE exposure](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2019-05-06T14:48:24.953) lasted 40 minutes. Five CoRoT samples landed during this interval, with median flux 23.87% below the local baseline. The median of ten CoRoT samples within ±0.035 day of the spectral midpoint was 0.696 of the full campaign median. The five strictly simultaneous samples gave 0.696 on the same scale.

The exposure ran from 2.65 to 1.98 hours before the infrared pair midpoint at HMJD 55922.295285. The pair immediately before the spectrum was near baseline. The next pair was 1.1% and 2.3% above it, followed by rises of 7.0% and 8.0% at 3.6 and 4.5 μm. No IRAC sample in our pairs landed inside the spectrum. These times constrain the order of the measurements. They cannot establish a physical delay or whether line emission increased before dust heated. Other optical events on this star have no comparable coincident spectra, as recorded in [the timing table](spectral_times.csv).

## What the spectral wings show

We subtracted the median of 38 contemporaneous sky fibers in each exposure and excluded the narrow Hα core, where nebular emission is a known complication in NGC 2264. The central velocity reference was set by the ensemble Li I minimum at 6708.32 Å, a relative alignment only. The table gives positive-emission integrals above the local continuum between 100 and 350 km/s on each side.

| Quantity | During dip | Median of other usable dates | Descending rank |
|---|---:|---:|---:|
| Blue wing | 38.05 Å | 18.50 Å | 2 / 18 |
| Red wing | 15.23 Å | 14.35 Å | 7 / 18 |
| Wing sum | 53.28 Å | 30.12 Å | 4 / 18 |
| Wing sum × relative CoRoT flux | 37.10 Å | 25.49 Å | 2 / 6 |
| He I 6678 | 0.77 Å | 0.68 Å | 9 / 18 |

The conspicuous part is the blue wing. Its integral is about twice the median on the other dates. The red wing is close to its usual value. Such asymmetry can arise from changing accretion flows, redshifted absorption or a wind. Emission at a given line-of-sight velocity does not uniquely locate the gas. [McGinnis et al. (2015)](https://arxiv.org/pdf/1502.07692#page=9) already identified high ultraviolet excess and large changes in veiling on this star. [Sousa et al. (2016)](https://arxiv.org/abs/1509.05354) discuss these GIRAFFE line profiles, nebular contamination and accretion in NGC 2264. The new comparison here is tied to the photometric event time. The existing literature and the measured gas emission leave ordinary star–disk activity quite plausible.

## How much depends on the background?

* All 21 spectra come from 19 UTC dates. Same-date repeats are combined by medians. On MJD 55938 the median sky exceeded the measured source-plus-background continuum, giving no usable nominal line measurement. The estimated sky fraction for the selected spectrum was 24.0%. The median continuum signal divided by the pipeline error was 18.3 per sampled pixel after subtraction, before additional sky uncertainty.
* Moving the common Hα reference by either −20 or +20 km/s leaves the primary ranks unchanged. Omitting sky subtraction or using half the median sky gives the wing sum third place of 19 and the proxy first of six. Doubling the sky leaves only 14 usable dates and four optical comparisons, below both minimum sample sizes. No prespecified reduction passes. See [line_checks.csv](line_checks.csv).
* **Additional diagnostic after the locked test.** The closest recorded sky position is 0.649 arcmin away. Using it alone, or the nearest three or five sky fibers, changes the combined-wing rank to 3/19, 5/19 and 4/18, respectively. All three give the largest optical-scaled proxy in the six-date campaign. The second-versus-first proxy ordering is therefore sensitive to local background. The higher nominal proxy on MJD 55912 came from a spectrum with a 72% sky share and low continuum signal. See [spatial_checks.csv](spatial_checks.csv).
* The Li I integral is 0.52 Å in absorption on the selected date. Two other spectra have narrow positive spikes inside that line window. Peak samples near 6706.47 and 6707.40 Å in the aligned frame are about 139 and 4 times the local continuum on MJD 55912 and 55918. These can corrupt the individual lithium integrals despite the three-pixel median filter. We retain the planned measurements and [flag the problem](li_audit.csv). We do not infer a quantitative change in veiling from them.

Flux-calibrated spectra would be needed to convert these ratios into line luminosity. Multiplication by broadband CoRoT flux only partially addresses a depressed continuum. Different stellar and disk colors, obscuration of the emission region and uncertain local sky remain. The observations support the presence of active gas during the optical minimum. They do not show that the gas powered a specific infrared rise.

## Data and reproduction

Based on observations collected at the European Southern Observatory under programme 088.C-0239(A). The [GIRAFFE/MEDUSA pipeline collection](https://doi.eso.org/10.18727/archive/27), [release documentation](https://www.eso.org/rm/api/v1/public/releaseDescriptions/73#page=5) and [processing notes](https://www.eso.org/observing/dfo/quality/GIRAFFE/pipeline/pipe_reduc.html) describe the data. [eso_products.csv](eso_products.csv) records the public archive identifiers and SHA-256 digests of the 21 science and 21 associated sky products. The downloads total about 31 MB. Source and sky files are paired by ESO DataLink. The science wavelengths are already heliocentric. The topocentric AWAV grid of the associated sky was transformed using the sum of GEOCORR and HELICORR from the science header and the relativistic Doppler factor. Agreement of the two grids is better than 0.00031 Å at every sample. The wavelength-by-wavelength field median is taken after interpolation onto the science grid.

Use Python, NumPy, pandas, requests, Astropy, SciPy and Matplotlib. The photometric event files are included. The analysis retrieves the same coeval IRSA photometry if the local cache is absent. Run from this directory.

~~~sh
python spectral_times.py
python retrieve_eso.py
python lines.py
python audit_lines.py
python line_figure.py
python test_lines.py
~~~

[Exposures](line_exposures.csv), [nightly medians](line_nights.csv) and [the display profile](line_profile.csv) are supplied. The displayed profile is resampled at 2 km/s for plotting, much finer than the instrumental resolution. Integrals use the original spectral grid with interpolated window boundaries. Tests cover synthetic asymmetric lines, missing data, an isolated spike and a separate numerical integration of the selected spectrum.
