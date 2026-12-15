# How accurately can we follow a carrier in HD 219134?

**A single orbital template is a useful local test for planet b under a circular-orbit assumption. It has poor sensitivity to a generic carrier on planet c or to either orbit across all eight visits.** A signal stationary in the system barycentre is much more predictable. A signal moving with the star shares an additional, measurable reflex velocity.

This is a forecast for the [eight Green Bank visits](../eight/) to HIP 114622. It uses optical spectroscopy, transit timings, astrometry and radio scan metadata. No radio powers, selected peaks or fitted radio frequencies enter the forecast. All quoted frequency scales use 1,420,405,750 Hz. A different carrier scales them almost linearly. This calculation alone cannot establish that a transmitter exists.

![Holdout velocities, drift predictions, uncertainty with time and simulated filter overlap](precision.png)

## What the archive can resolve

There are 24 ON and 24 interleaved OFF scans. The first ON scans span 182.281 days from 2016 August 22 to 2017 February 20. Each scan contains 16 integrations of 18.253611008 s on a 2.793967724 Hz channel grid. One channel corresponds to 0.590 m/s. A constant drift that traverses one channel in 292.058 s is 0.00957 Hz/s.

The table reports the median over visits of half the 16th-to-84th percentile interval in **frequency change**, in Hz. Each realization keeps one orbit across all times. Local columns start at the first ON in each visit. The final column compares the first ON of each later visit to the first ON of the campaign, so the unknown constant frequency cancels.

| Source model | 18.25 s | One scan | ON 1 to ON 3 | Across visits |
|---|---:|---:|---:|---:|
| Star with five reflex terms | 0.00025 | 0.0040 | 0.0189 | 2.23 |
| b, circular | 1.59 | 25.5 | 119 | 2,521 |
| b, small eccentricity stress test | 8.46 | 135 | 634 | 14,532 |
| b, eccentricity fitted from RV | 15.2 | 244 | 1,115 | 37,505 |
| c, eccentricity fitted from RV | 12.35 | 198 | 918 | 28,358 |

The system barycentre has no Keplerian velocity in its own frame. Its perspective-only formal uncertainty across visits is 0.00028 Hz. An independent Earth ephemeris comparison changes relative predictions by up to 0.015 Hz. The latter is a more useful scale check. Neither value accounts for telescope clock, tuning, spectral response or unmodelled source motion.

The nominal b and c first-scan drift uncertainties are about 0.087 and 0.68 Hz/s at the median visit. Rates have both signs. Across **all ON scans**, b runs from −13.77 to +13.39 Hz/s, c from −6.33 to +4.38 Hz/s. During a single integration the signal can sweep through 252 Hz for b and 116 Hz for c. At the middle of a scan the true trajectory differs from a straight chord by as much as 3.64 Hz for b and 0.66 Hz for c. Use chronological times even when the archive labels are out of sequence.

The detailed tables are [per-scan predictions](predictions.csv), [conditional uncertainty by interval](uncertainties.csv), [summaries](accuracy.json) and [alternative models](alternatives.csv). The per-scan rate and width use the fixed reference frequency times the change in multiplier. The uncertainty calculation instead fixes the received frequency at the start of each comparison. The small normalization difference matters when reproducing a value numerically.

## Frequency multiplier API

Run from the repository root with Python, NumPy and Astropy. The shipped model requires only [core.py](core.py), [model.py](model.py), [fit.json](fit.json) and [astrometry.csv](astrometry.csv) inside this directory. No web access is required.

```python
import numpy as np
from velocities.model import frequency_ratio, ensemble

first = 57622.33394675926                  # MJD UTC at GBT
mjd = first + (np.arange(16)[:, None] + np.arange(9)[None, :] / 8) * 18.253611008 / 86400
q = frequency_ratio(mjd, "b", reference_mjd=first)
received_hz = 1420405750.0 * q             # here 1420405750 is received at 'first'

draws = ensemble(64, seed=219134)
samples = frequency_ratio(mjd, "b", reference_mjd=first, draws=draws)
assert samples.shape == (64, 16, 9)
```

- With no reference time, multiply by a free constant source frequency in the common convention. With a scalar reference time, the result is the ratio to the received frequency at that time. Keep that time fixed across visits. If a separate intercept is fitted for each visit, the test no longer demands a common carrier across the campaign.
- All arrays retain their shape. A shared dictionary from `ensemble` adds a leading draw axis. Use the same draws across ON, OFF and every visit. Batch draws or times for large searches. The nominal call was checked on a (48, 16, 9) array.
- `"system"` includes the moving observer and secular and annual perspective terms. `"star"` adds reflex motion from b, c, d, f and h. `"b"` and `"c"` also include the planet's orbit relative to the host. Every call uses the HD 219134 direction, including for OFF times. The model predicts what a source at the target direction would do in a sidelobe.
- For an eccentric alternative use `solution="free_b"` in the nominal call and when making the draws. Passing draws supplies the orbit parameters directly. `ensemble(..., b_eccentricity_sd=0.01)` adds small independent eccentricity-vector components to the circular solution. `solution="no_sinusoids"` and `solution="holdout"` test optical-model dependence.
- Positive drift means rising physical topocentric frequency. The archive has a negative channel increment, so increasing frequency moves to smaller channel numbers. The nominal b drift during the first ON is +12.54 Hz/s and c is −6.33 Hz/s. The system drift is −0.07172 Hz/s.

## Observer and source conventions

[Gaia DR3 source 2009481748875806976](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3&Source=2009481748875806976) has parallax 152.864 mas and proper motion (+2074.414, +294.452) mas/yr. Propagate its J2016.0 ICRS position in Cartesian space. The [GBT operator coordinates](https://www.gb.nrao.edu/~fghigo/gbtdoc/vlbinfo.html) are (882589.638, −4924872.319, 3943729.355) m. Convert site MJD UTC to TDB and add projected barycentric light time before evaluating the optical ephemerides. BJD TDB minus JD UTC ranges from −106.48 to +357.60 s here.

The observer factor is one plus the [Astropy barycentric radial-velocity correction](https://docs.astropy.org/en/stable/api/astropy.coordinates.SkyCoord.html#astropy.coordinates.SkyCoord.radial_velocity_correction) divided by the speed of light, evaluated at the propagated finite-distance direction. We divide by the changing projection of the stellar space velocity relative to its J2016 value, retaining parallax and perspective acceleration. The Gaia radial velocity is used for this geometry only. The constant systemic Doppler factor, source gravitational offset and other constant frequency terms are absorbed into the trial carrier. This follows the multiplicative convention of [Wright & Eastman (2014)](https://doi.org/10.1086/678541).

The [checks](checks.json) compare that implementation with Astropy's full proper-motion path and a separate [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) DE441 Earth state at each scan start. Astropy's full correction agrees within 0.00000032 Hz. Projected DE441 and built-in Earth velocities differ by at most 0.00253 m/s. The projected observatory rotation reaches 164 m/s. Omitting the changing projection of the source space velocity shifts predictions by up to 1.38 Hz between visits.

Write the planet's positive coordinate toward Earth as z. At inferior conjunction we minimize sky separation, allowing for inclination and eccentricity. Then the stellar RV for each orbit is positive for recession and proportional to `cos(f + omega) + e cos(omega)`. The planet's velocity **toward** Earth is the relative orbital speed projected with this same angular factor, minus the sum of stellar RVs. A circular planet has zero relative line-of-sight speed at transit and recedes one quarter orbit later. The code checks that b reaches −133.956 km/s at that phase.

For source speed v toward the observer the longitudinal multiplier is `1 / (1 - v/c)`. The planet term includes two iterations of the differential path delay `(z - z_at_transit)/c` and the leading varying transverse Doppler and stellar-potential shifts. Dropping the differential light time changes relative predictions by up to 474 Hz for b and 285 Hz for c. Dropping the varying relativistic terms changes c by up to 56 Hz. This is a relative template, with observed periods used as orbital periods. A constant systemic time-dilation correction to the inferred Keplerian speed would be of order 2 × 10⁻⁵ fractionally at the Gaia radial velocity, well below the mass uncertainty. Absolute carrier frequencies and a phase-connected relativistic orbit are outside its scope.

## Optical timing and velocity inputs

The timing anchors bracket the radio observations. [Gillon et al. (2017)](https://arxiv.org/abs/1703.01430) provide the Spitzer epochs, inclinations and the circular b hypothesis motivated by tidal damping. [Seager et al. (2021), Table 3](https://doi.org/10.3847/1538-3881/abcd3d) provide independent TESS epoch estimates. We treat the TESS BJD values as BJD TDB.

| Planet | Spitzer BJD | TESS BJD | Cycles | Mean period (days) | Inclination |
|---|---:|---:|---:|---:|---:|
| b | 2457126.69913 ± 0.00087 | 2458765.95501 ± 0.00047 | 530 | 3.092935623 | 85.05° ± 0.09° |
| c | 2457474.04591 ± 0.00088 | 2458766.16927 +0.00069/−0.00066 | 191 | 6.765043770 | 87.28° ± 0.10° |

The formal period uncertainties from the two anchors are 0.16 and 0.51 s. Extrapolating the earlier published periods alone misses the TESS anchor by 7.34 and 127.56 min, with propagated uncertainties of about 7.76 and 90.78 min if covariances are neglected. Such offsets do not establish transit-timing variations. The short TESS-only period for c differs from the long-baseline estimate by 9.09 s, about three quoted TESS period errors. Its fitted epoch and period may be correlated.

Cross-checks are intentionally kept separate. The [ExoClock b epoch](https://ui.adsabs.harvard.edu/abs/2023ApJS..265....4K/abstract) differs by −73 s. Later [NASA Exoplanet Archive TOI 1469.01 and 1469.02](https://exoplanetarchive.ipac.caltech.edu/overview/HD-219134) epochs differ by +22 and +97 s. Back-propagating the TOI periods and epochs instead shifts conjunctions in the GBT season by −211 to −226 s and +238 to +248 s. Their resulting changes in radio frequency relative to the first visit reach 5.88 and 2.64 kHz. These catalogues can share input photometry. Our extra 120 s per anchor is a sensitivity assumption, not a measured timing scatter or an envelope covering every ephemeris.

The mass prior is 0.779 solar masses with statistical 0.015 and systematic 0.006 added in quadrature, from [Bétrisey et al. (2026)](https://arxiv.org/abs/2610.13200). [Li et al. (2025)](https://arxiv.org/abs/2502.00971) report 0.763 from the same KPF asteroseismology. This alternative alone changes relative shifts by up to 4.99 kHz for b and 3.29 kHz for c. Circular orbital speed scales as the cube root of mass, so precise transit times cannot fix this limitation.

### Stellar radial velocities

[Harada et al. (2025)](https://doi.org/10.3847/1538-3881/ae0b62) supply the [RV series](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/170/343/table5&HD=219134) and [signal classifications](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/170/343/table6&HD=219134). We replace their 67 HARPS-N entries with the 97-row [Motalebi et al. (2015) HARPS-N table](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/584/A72/table6) to avoid double counting. After one missing velocity, 1,255 rows remain, comprising 66 Hamilton, 510 HIRES-post, 582 Levy and 97 HARPS-N measurements. Instrument zero points have no physical significance here.

[rvfit.py](rvfit.py) fits the stellar RVs with b and c tied to the photometric ephemerides. It initializes d, f and h near the spectroscopic periods and inferior conjunctions in the Harada table. It fits per-instrument offsets and slopes, activity indices where available, and sine and cosine terms at the reported 43.475-day rotation signal and 192.32-day candidate. These terms help describe the optical velocities and contribute no physical acceleration to the nominal radio templates. The five known-companion entries in the Harada table define the adopted set. We omit the disputed roughly 94-day g signal and treat f separately in sensitivity checks.

Three robust least-squares passes estimate per-instrument jitter. The fit mildly shrinks each free eccentricity component toward zero with a scale of 0.18. We estimate a conditional covariance from the local Jacobian and enlarge marginal uncertainties where a ten-day cluster sandwich estimate is larger. The draws are Gaussian approximations conditional on this model, with the timing anchors, inclination and mass sampled separately. They do not sample all aliases, clock errors, correlated stellar activity, or a full photodynamical posterior.

| Body | Adopted period (days) | Fitted stellar semi-amplitude (m/s) |
|---|---:|---:|
| b | 3.092936 | 2.142 ± 0.107 |
| c | 6.765044 | 1.240 ± 0.116 |
| d | 46.7638 | 3.446 ± 0.165 |
| f | 22.7977 | 2.101 ± 0.158 |
| h | 2153.5 | 5.697 ± 0.192 |

For c the fitted (e cos ω, e sin ω) is (−0.0044 ± 0.0400, +0.0826 ± 0.0748). With the nuisance sinusoids removed, it moves to about (−0.056, +0.003), changing relative radio offsets by up to 109 kHz. Allowing b to be eccentric yields (+0.0035 ± 0.0245, +0.1268 ± 0.0468), with small improvement in overall residual scatter. Its radio trajectory can move by up to 138 kHz. Spectroscopy here does not uniquely constrain either waveform at channel precision.

**Withheld season check.** We excluded all 51 velocities from BJD 2457600–2457810 and refitted each alternative on the other 1,204 measurements. The [holdout predictions](holdout.csv) have RMS residuals of 2.38 m/s for all five planets, 3.06 for outer terms only, 5.61 for b and c only, and 6.07 for nuisance terms only. The increase from omitting f alone is 0.18 m/s with a paired ten-day block bootstrap interval of −0.29 to +0.64 m/s across 17 blocks. This season gives weak independent leverage on f. Published period choices and starting basins already used the full record, so this is a conditional prediction check. The residuals also contain measurement noise and stellar activity.

Removing d, f and h without refitting changes the predicted star-frame offset by up to 18.36 Hz. Removing f alone gives 18.01 Hz. If the Harada 192-day candidate were an additional physical orbit at the reported phase, it would move these predictions by up to another 13.57 Hz. These are structured alternatives to the formal 2.23 Hz uncertainty. The system-barycentre template is unaffected.

## Perturbations and transit timing

[dynamics.py](dynamics.py) integrates a Newtonian star plus five planets from a common epoch with DOP853. It converts the RV amplitudes to masses using the adopted inclinations, assumes edge-on outer orbits and a common node, and iteratively adjusts the inner osculating periods and conjunction times to recover both photometric anchors. It finds minima of projected star–planet separation on the near side. All results are **conditional simulations**. No individual observed timing residuals were fitted.

- In the nominal integration the largest departures from the linear ephemerides during the GBT season are about 6 s for b and 19 s for c. A tighter integration tolerance changes the timing series by at most 0.15 s. In the free-eccentricity b alternative the seasonal excursions reach 27 and 82 s.
- Compared at the same coordinate times with light delay and relativistic terms switched off in both models, the nominal integration changes the frequency shifts relative to the first ON by up to about 0.72 kHz for b, 1.20 kHz for c and 1.34 Hz for the star. The change across one scan reaches 6.2 and 3.5 Hz for b and c. Timing deviations alone do not describe changes to velocity amplitudes or eccentricity vectors.
- The outer initial elements are one choice of osculating interpretation of fitted spectroscopic orbits. This exercise omits a simultaneous N-body RV refit, unknown nodes, general-relativistic precession, tides and any extra planets. Treat [these shifts](dynamics.json) as a scale check, without adding them in quadrature to the conditional ensemble.

## How to preserve sensitivity

[overlap.py](overlap.py) simulates 1,024 possible orbits per scenario. In each integration the line has equal total energy uniformly spread over its frequency sweep or one channel, whichever is wider. Under white noise, the normalized inner product gives the S/N retained by the nominal template relative to a filter with exact knowledge of the swept line. Summing the piecewise-linear overlaps of these rectangular profiles lets us optimize one continuous reference frequency for the whole group. The optimization uses the hidden signal track. It ignores bandwidth cuts, channel response, correlated noise, OFF vetoes and the number of frequency trials.

| Underlying source, matched with the frozen nominal orbit | One scan | Three ON scans | All eight visits |
|---|---:|---:|---:|
| b, circular | 0.979 | 0.862 | 0.242 |
| b, small eccentricity components of scale 0.01 | 0.900 | 0.365 | 0.081 |
| b, RV-fitted eccentricity | 0.394 | 0.138 | 0.036 |
| c, RV-fitted eccentricity | 0.537 | 0.182 | 0.051 |

These are medians, with [per-group intervals](overlap.csv) and pooled rows marked −1. Even a perfectly matched swept signal has a separate sensitivity cost. For equal integrated power, its median all-visit S/N relative to a stationary unresolved line is 0.137 for circular b and 0.251 for c. These calculations are idealized forecast ratios. Determine actual recovery by injecting lines into measured spectra and running the entire candidate and control procedure.

Practical search choices follow from these scales.

1. For a narrow stable carrier, first test the system barycentre. A transmitter deliberately compensating for local orbital motion is one physical interpretation. A source following stellar motion needs separate allowance for reflex alternatives and secular drift.
2. Integrate the predicted trajectory over each stored spectrum, normalize for the spread of power, and use the exact sample windows. The archive cannot recover phase or undo power already averaged over 18.25 s.
3. For b and c, share physical draws across all epochs. A computationally cheaper first pass can search a bank of within-visit slopes and curvatures, retaining frequency, uncertainty and measured width. Then test a **single** orbit and carrier against the retained data, including withheld visits. A fixed circular b orbit is a narrow subhypothesis. Independent frequency choices in every scan dramatically weaken the evidence.
4. Calibrate every additional orbital or frequency trial against identically processed controls and injections. For a persistent signal, replay the same sky direction and time law in OFF scans. A transmitter on a rotating surface, an orbiting satellite, intrinsic chirp or active Doppler compensation can invalidate the assumed planet-centre waveform. The search cannot exclude such sources in general.

## Reproduction and data provenance

The small data tables here preserve the numerical inputs used in the forecast. Credit belongs to the source catalogues and articles linked above. This research used the VizieR catalogue access tool, CDS, Strasbourg, France, the NASA Exoplanet Archive operated by Caltech under contract with NASA, Gaia DR3 and JPL Horizons. Scan times come from [the project's metadata](../network/scans.csv) and are cross-checked against [HDF5 header metadata](../eight/headers.csv) when present. No HDF5 input is needed here.

Run from this directory in a Python environment with NumPy, pandas, SciPy, Astropy, Requests and Matplotlib. The reference run used Python 3.14 and the Astropy built-in solar-system ephemeris with IERS automatic downloading disabled.

```sh
python rvfit.py
python check.py
python validation.py
python accuracy.py
python dynamics.py
python overlap.py
python plot.py
```

The refit writes `cache/refit.json` and leaves the frozen `fit.json` in place. On the reference machine both JSON files were byte identical. Other numerical libraries can change the last digits. The withheld-season fit is also checked against the frozen parameters. The N-body script is the slowest step. The tests and tables otherwise use the frozen solution.

Optional source refreshes should be run in a separate working copy. `python fetch.py` obtains the VizieR tables using the queries in [sources.json](sources.json) and regenerates the RV and astrometric inputs. Raw hashes include service headers with timestamps. If [earth.csv](earth.csv) or [toi.csv](toi.csv) is absent, `check.py` retrieves it respectively from the [JPL Horizons vector API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) or the [NASA Exoplanet Archive TAP service](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html) for TIC 283722336. Run the scripts in the order shown so that the TOI comparison is available to the alternative-model calculation.
