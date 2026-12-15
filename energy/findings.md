# Can the M dwarf wind power the infrared variation of LHS 1817?

**It could, if capture and conversion to modulated infrared light are efficient. The Swift observations disfavor one specific way of releasing the energy.** A persistent, visible hot shock radiating five times the 2010 infrared scale predicts **35.2 hard X-ray photons** for the fiducial white dwarf. Swift recorded **five** in the two apertures combined. Four lie close to another catalogued object. Neither observation coincided with the 2010 infrared state. An intermittent source or one that cools mostly through cyclotron radiation remains viable.

![Swift photon positions in 2006 and 2025 and the dependence of the shock limit on white dwarf mass](swift.png)

## What is measured in this binary?

* [Winters et al. (2020), Table 5 and §4.2.1](https://doi.org/10.3847/1538-3881/ab8d31) measured a single-lined orbit with period 0.30992678 ± 0.00000048 days. Interpreting the optical ellipsoidal variation gives inclination 27.8° and white dwarf mass 1.03 ± 0.08 solar masses. Using rotational broadening with synchronization and alignment gives 36.3° and 0.64 (+0.25, −0.14) solar masses. These depend on different assumptions.
* [O’Brien et al. (2026), Tables 1–3](https://doi.org/10.1093/mnras/stag1195) detected the white dwarf with HST/STIS in 2025. Their fit used an active M dwarf proxy and a hydrogen atmosphere. They found 6,300 K at fixed log g = 8 in cgs units, with a 6,200–7,200 K range when allowing for gravity. The M dwarf has mass 0.27 ± 0.01, radius 0.29 ± 0.01 and luminosity 0.0080 ± 0.0002 in solar units. At the adopted 16.28 pc the distance error is below 0.1%.
* Swift/UVOT UVM2 flux densities for the unresolved binary were 20.4 ± 0.5 in 2006 and 14.9 ± 0.5 in 2025, in units of 10⁻¹⁶ erg s⁻¹ cm⁻² Å⁻¹. Active-star emission lines, red scatter in the STIS near-UV data and a reported flux calibration discrepancy complicate separation of the two stars. O’Brien et al. fitted the combined X-ray spectrum as a coronal plasma, assuming negligible white dwarf emission. Their **0.1–2.4 keV** luminosity is 2.50 (+0.23, −0.26) × 10²¹ W for that model.
* The authors invoked long-term wind accretion to motivate the hydrogen atmosphere. **We found no direct white dwarf field measurement, quantitative field upper limit, donor wind rate or measured accretion rate for LHS 1817** in these studies or searches under G 249-36, 2MASS J06052936+6049231 and Karmn J06054+608. Rapid M dwarf rotation is independently [measured](https://doi.org/10.3847/1538-3881/aabccb). A [possible 4–5 MG cyclotron assignment](../magnetic/findings.md) comes from the WISE passbands alone.

## Wind budget

The [2010 W2 and W3 harmonics](../magnetic/physics.json) require an isotropic-equivalent spectral modulation scale A of **4.71 × 10²¹ W**. This uses the largest detected photon yield per unit energy in each filter. It measures the minimum integrated absolute modulation under that model. A changing viewing angle can produce a wave without changing the total power. Resampling the 12 paired scans gives a [conditional 95% interval](infrared.json) of **3.01–6.59 × 10²¹ W**. We retained 19,657 of 19,999 draws with at least six distinct scans. This interval omits calibration errors, aliases, blending and any bolometric correction.

Let η be the efficiency of turning accretion power into this modulated component, b the directional enhancement toward us and f the fraction of the wind that reaches the white dwarf. Then the required wind loss rate is

~~~text
Mdot_wind = A R_WD / (G M_WD f η b).
~~~

At 0.60 solar masses and log g = 8, the radius is 8,923 km. The required **captured** rate is 8.38 × 10⁻¹⁵ / (η b) solar masses per year. The coefficient spans 2.45 × 10⁻¹⁵ to 1.07 × 10⁻¹⁴ across the [mass and gravity scenarios](binary.csv). At η = 0.1 and b = 1, the accretion power is 4.71 × 10²² W, about half the fiducial white dwarf photospheric luminosity from its radius and temperature. Lowering η to 0.01 costs ten times more wind. A factor two of beaming halves the rate.

The separation is 1.77–2.15 solar radii. The donor fills about half its [Roche lobe](https://doi.org/10.1086/160960), making ordinary photospheric overflow unlikely. The table uses 0.60 solar masses, η = 0.1 and b = 1. The mechanical cost estimates the energy to escape an isolated donor and reach the indicated speed.

| Capture scenario | Fraction captured | Required wind, solar masses/yr | Mechanical cost as % of M dwarf luminosity |
|---|---:|---:|---:|
| Assumed efficient capture, 600 km/s | 50% | 1.68 × 10⁻¹³ | 0.12 |
| Assumed partial capture, 600 km/s | 10% | 8.38 × 10⁻¹³ | 0.62 |
| Cold radial wind, 600 km/s | 2.14% | 3.93 × 10⁻¹² | 2.89 |
| Cold radial wind, 800 km/s | 0.78% | 1.08 × 10⁻¹¹ | 11.1 |

For the radial estimate we use Bondi–Hoyle capture with relative speed u² = v² + v_orb², fraction (GM)² / (a² v u³), orbital separation a and wind speed v. The orbital speed is 300 km/s and the donor escape speed 596 km/s. At 400 km/s the nominal capture radius exceeds the white dwarf Roche radius. Even at 600 km/s it is 61% of that radius. The [wind grid](wind.csv) illustrates scales only. Magnetic topology can redirect the flow or suppress escape, as in [Cohen et al. (2012)](https://doi.org/10.1088/2041-8205/746/1/L3). Its efficiency here is unknown. A hypothetical 5 MG dipole scaled as radius⁻³ gives only 1.7 G at the donor center in the fiducial case.

[Wood et al. (2021)](https://doi.org/10.3847/1538-4357/abfda5) inferred about 2 × 10⁻¹⁴ and 6 × 10⁻¹³ solar masses per year from astrospheric absorption for EV Lac and YZ CMi. At those rates LHS 1817 would require f η b of at least **0.42 and 0.014**, respectively, for the fiducial mass and central amplitude. These examples set a scale, with no universal upper bound. [Schmidt et al. (2005)](https://doi.org/10.1086/431969) found magnetic binaries with accretion rates around or below 10⁻¹³ solar masses per year. The required captured rate is plausible in this regime. Supplying it with a fast isotropic wind is demanding.

## The test fixed before opening the Swift events

[The public protocol](https://github.com/Griboedow/seti-on-a-shoestring/commit/45188ba) specified a persistent optically thin shock with bolometric bremsstrahlung luminosity **5 A**. One realization radiates 50% of the accretion energy as hot bremsstrahlung, with η = 0.10 and b = 1. The published soft X-ray result was already known. We tested the **3 to below 8 keV** prediction in cleaned Swift/XRT photon-counting data, using a 20-pixel (47.1″) radius around the predicted position at each epoch.

| Visit | Live seconds | 0.3–3 keV | 3–8 keV | Predicted hard counts | 95% upper limit on bolometric shock / A |
|---|---:|---:|---:|---:|---:|
| [2006 Aug 19](https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2006_08/00036027001/xrt/) | 2,250 | 77 | 5 | 25.77 | 2.04 |
| [2025 Sep 24](https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_09/00036027002/xrt/) | 949 | 23 | 0 | 9.46 | 1.58 |
| Constant luminosity across both | 3,199 | 100 | 5 | 35.22 | **1.49** |

All five photons count against the limit, including any from the corona, sky or detector. A 40–80 pixel annulus contains seven and zero hard events respectively. At the fixed prediction the Poisson probability of five or fewer is 2.64 × 10⁻¹⁰. This conditions on the specific luminosity, spectrum and response. The one-sided exact 95% upper limit is **10.51 expected counts**. For 0.60 solar masses that gives 7.03 × 10²¹ W bolometric or **1.26 × 10²¹ W in 3–8 keV**. With the assumed η and b the persistent hot component can take at most about 15% of the inferred accretion power at the central amplitude.

The [event positions](events.csv) reveal possible confusion. Four of five hard photons fall 15–20 pixels from the binary and within 5 pixels (11.8″) of **AllWISE J060534.70+604856.0**, 42.5″ from LHS 1817 in 2006. Twelve soft events also lie within 5 pixels of this [catalogue position](../magnetic/neighbours.py). The association was noticed after inspection and is uncertain. This is a different object from the 9.5″ neighbor in the WISE analysis. Both [smaller apertures](apertures.csv) keep one hard photon in 2006 and zero in 2025. Their limits on the same ratio are 0.76 at 10 pixels and 0.70 at 15 pixels.

## What could evade this test?

* **Mass and spectrum.** We set kT = 3 μ mₚ GM / (8 R) with μ = 0.62, giving 21.66 keV at 0.60 solar masses. The single-temperature energy spectrum is proportional to exp(−E/kT) with unit Gaunt factor and negligible absorption. The published coronal fit assumed a hydrogen column of 10¹⁸ cm⁻². Across the 0.50–1.11 solar mass scenarios (17–74 keV) the [hard-band limit](limits.csv) stays within 1.25–1.30 × 10²¹ W. The bolometric ratio limit grows from 1.24 to 4.38. The grid uses the published gravity endpoints and interpolates log g for the intermediate cases. An illustrative cooling flow with equal power per unit temperature from zero to the shock temperature gives 1.01 at 0.60 solar masses.
* **Calibration and infrared errors.** Dropping the response to all incident photons outside 3–8 keV and further reducing throughput by 25% raises the ratio limit to 2.02 at 0.60 solar masses and 5.91 at 1.11. The latter no longer excludes the benchmark. At the low end of the infrared resampling interval all ratios to A increase by a factor 1.57. The quoted Poisson limits include neither uncertainty.
* **Timing and viewing angle.** The [good-time intervals](windows.csv) cover phases 0.32–0.36 and 0.54–0.58 in 2006 and 0.23–0.26 in 2025. Formal extrapolation errors are about 0.022 and 0.013 cycles. Neither visit sampled the [2010 infrared maximum](../phase/findings.md) near phase 0.95. An illustrative X-ray visibility factor 1 + cos[2π(phase − 0.95)] relaxes the limit on the mean ratio to 4.14 at 0.60 solar masses and 12.15 at 1.11. A short-lived, occulted, absorbed or efficiently cyclotron-cooled source could be much fainter in these visits. The later W2 amplitude [declined markedly](../magnetic/findings.md).

The hard-photon deficit disfavors the specified steady hot shock. It does not choose between a transient magnetic source, heated material, ordinary stellar variability or contamination. A repeat infrared bright state with simultaneous hard X-rays and phase-resolved circular polarization across a series of infrared harmonics would provide a stronger test. No evidence of technology follows from this budget.

## Reproduction and calibration

Run here with Python, NumPy, pandas, SciPy, Astropy, requests and Matplotlib. The [input manifest](inputs.csv) records the mission and calibration URLs and SHA-256 digests, about 17 MB. The infrared calculation uses the committed [paired scan data](../magnetic/scans_four.csv) and [bandpass integrals](../magnetic/physics.json). The field position is the [IRSA AllWISE](https://irsa.ipac.caltech.edu/Missions/wise.html) catalogue entry at (91.39461°, 60.81556°).

~~~sh
python retrieve.py
python wind.py
python xrt.py
python verify.py
python plot.py
~~~

We propagated Gaia DR3 1005873614080407296 with proper motion and annual parallax to the two [exposure grids](positions.csv). The analysis uses grades 0–12 and channels 300–799, the applicable [2006](https://www.swift.ac.uk/analysis/xrt/files/SWIFT-XRT-CALDB-09_v18.pdf) and [2025](https://swift.gsfc.nasa.gov/caldb/docs/xrt/SWIFT-XRT-CALDB-09_v22.pdf) redistribution matrices with their quantum efficiencies, mirror/filter areas and energy-dependent vignetting at the nominal pointing. We integrated the [Swift point spread function](https://www.swift.ac.uk/analysis/xrt/SWIFT-XRT-CALDB-10_v01.pdf) over the live-time-corrected exposure maps. Effective exposures are 1,850 and 749 s. This independent approximation uses incident energies 0.3–12 keV and does not run XRTDAS or fit a detailed plasma model. The verifier checks the public input hashes, recomputes the hard response by directly summing the grouped channel intervals, solves for the Poisson bound and checks energy conservation across the wind grid.
