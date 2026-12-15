# LHS 1817 and magnetic binaries in the same infrared survey

**AM Herculis provides a natural partial analogue.** In this confirmed magnetic binary the 4.6 and 12 µm variations peak almost together, and the fractional excursion is much stronger at 12 µm. In physical flux units its changing component is substantially redder than the one in LHS 1817. Adding constant starlight cannot remove this difference. No comparison binary passed the full test.

**The strongest distinction was the subsequent decline.** In LHS 1817 the 4.6 µm semiamplitude fell from 5.80% in the first 2010 campaign to a median 0.83% across 21 seasons in 2014–24. The early-to-late ratio of 7.0 exceeded all 84 prespecified controls with a usable early amplitude and at least five later seasons. The next highest ratio was 2.59 in LTT 560. This descriptive ranking concerns a star already selected for an infrared anomaly. This ranking cannot establish the probability of a discovery.

![Two observed orbital waveforms, the variable color and phase comparison, and the decrease in W2 amplitude](comparison.png)

## What was predicted

[The plan](protocol.md) and [input list](sample.csv) were [published before retrieving the comparison photometry](https://github.com/Griboedow/seti-on-a-shoestring/commit/c1f6bbe). The known [2010 signal in LHS 1817](../phase/findings.md) supplied the template. The optical lists were chosen independently of WISE brightness. The literature already reported mid-infrared variability for several polars, notably [Harrison & Campbell (2015)](https://doi.org/10.1088/0067-0049/219/2/32). This check asks how closely the varying spectra agree.

For each star, fit a constant and one sine and cosine at its published orbital period. Let z be the cosine coefficient plus i times the sine coefficient, in nominal WISE mJy. Its magnitude is the semiamplitude. Its argument divided by 2π gives the phase of maximum. The **ratio z3/z2** uses W3 (12 µm) and W2 (4.6 µm) on common scans. It cancels the phase origin, distance, and any steady additive light in each band. It cannot remove additional variable sources.

The 12 simultaneous scans of LHS 1817 give **7.41 ± 1.44 and 3.80 ± 0.41 mJy** respectively in W2 and W3. This predicts a ratio of 0.513 and a W3 peak 0.037 cycles after W2. The fixed search window allowed a factor 1.5 in amplitude ratio and 0.10 cycles either way in relative phase. Both amplitudes had to exceed three estimated errors and the fixed prediction had to improve on constant W3. A stronger match would also need similar fractional amplitudes.

## The available comparisons

The [optical selection](selection.csv) uses [Ritter & Kolb 7.24](https://wwwmpa.mpa-garching.mpg.de/RKcat/), [Parsons et al. (2021), Table 2](https://arxiv.org/abs/2101.08792) and [AR Sco](https://doi.org/10.1038/nature18620), with [Gaia DR3](https://gea.esac.esa.int/archive/) distances up to 300 pc. We separated the Parsons magnetic sample, which includes probable wind-accreting systems and substellar companions. Some detached comparators may also be magnetic. These heterogeneous systems span different temperatures, accretion states and viewing angles.

| Comparison group | Selected | Usable W1 / W2 / W3 / W4 in four-band data | Usable W2 and W3 pair | Both amplitudes ≥3 errors | At least five later W2 seasons |
|---|---:|---:|---:|---:|---:|
| Detached K/M plus WD | 61 | 56 / 53 / 16 / 2 | 16 | 0 | 58 |
| Magnetic systems from Parsons | 11 | 8 / 8 / 2 / 0 | 2 | 0 | 9 |
| Other catalogued polars | 31 | 24 / 24 / 12 / 2 | 12 | 3 | 25 |
| AR Sco | 1 | 0 / 0 / 0 / 0 | 0 | 0 | 1 |

A usable fit requires eight distinct scans, a largest phase gap ≤0.40 and a fitted average at least five estimated errors above zero. W3 is the principal limitation. AR Sco missed the four-band phase cut with a 0.445-cycle gap. See [coverage](paired_coverage.csv), [paired measurements](paired.csv) and [all systems](comparison.csv).

| System | Common scans | W2 / W3 fractional semiamplitudes | W3/W2 varying mJy ratio, paired bootstrap 95% interval | W3 minus W2 peak, cycles | Later W2 median |
|---|---:|---:|---:|---:|---:|
| LHS 1817 | 12 | 5.60% / 11.47% | 0.513 [0.393, 0.729] | +0.037 | 0.83% |
| AM Her | 36 | 16.58% / 43.90% | 1.411 [1.140, 1.689] | −0.008 | 13.30% |
| BL Hyi | 19 | 26.65% / 23.30% | 0.948 [0.630, 1.627] | −0.060 | 28.68% |
| V834 Cen | 19 | 13.85% / 37.91% | 2.560 [1.211, 8.247] | −0.248 | 4.98% |

These are all the primary controls with both harmonics resolved by the specified cut. Their ratios are outside the window. BL Hyi has large uncertainties and its interval overlaps the target's. The different early W2 estimates for LHS 1817 use 12 matched scans here and all 13 clean W2 scans in the decline comparison. The periods are external. The phase origin for a control is arbitrary and has no physical alignment with the target's conjunction.

**AM Her is the clearest parallel.** The LHS template explains 48.7% of the weighted W3 variance, compared with 83.4% when W3 amplitude and phase are free. The joint ordering score gives p = 0.0001 and Holm-adjusted p = 0.003 over 30 comparisons. This tests whether the records follow the orbital ordering. Even a badly underestimated amplitude can score highly when the phase is right. Removing one scan at a time gives ratios of 1.35–1.47 for AM Her and 0.46–0.56 for LHS 1817. The [paired bootstrap](checks.csv) resampled whole scans 19,999 times, retaining draws with at least six distinct scans.

AM Her also varies strongly in W1 (3.4 µm), by 15.3%, compared with 0.9% in LHS 1817. The latter has partially saturated W1 pixels and a coadd halo warning. W4 (22 µm) gives 66.7% and 42.0% respectively. The free-phase W4 permutation probabilities are 0.0061 and 0.0542, exploratory and unadjusted. Neither system has enough clean W4 aperture detections for a separate check. The W4 inference is particularly uncertain for LHS 1817.

A tempting exception is the **second** 2010 visit to V1043 Cen. The ratio is 0.515 and the lag −0.028 cycles, but W3 reaches only 2.0 estimated errors. The ratio interval is 0.19–1.02 and an alternate extraction gives only 0.92 errors in W3. A second visit to RR Cae likewise gives a ratio of 0.514 with neither band resolved. These are examples of why amplitude precision and the first-visit rule matter. The [eclipsing, low-field polar V2301 Oph](https://academic.oup.com/mnras/article/379/3/1209/1042129) has a nominal ratio of 0.414, also poorly measured. None supplies a verified match.

## How informative was the absence of a match?

We injected 3,000 randomly phased sinusoids per eligible binary into constant light at its measured averages, with independent Gaussian errors at its real scan times. With the **target fractional waves** of 5.6% and 11.5%, only AM Her and five detached comparators recovered both at least 80% of the time. The five were BPM 71214, DE CVn, EG UMa, RR Cae and V471 Tau. In these five, measured W2 and W3 semiamplitudes never exceeded 2.7% and 4.8% respectively. Their paired W2−W3 colors span 0.064–0.199 mag. LHS 1817 has 0.331 mag, while all 14 eligible magnetic systems are redder at 0.692–2.155 mag. Requiring measurable W3 preferentially admits red distant systems.

A second injection held the **absolute varying color** fixed and set W2 to 5.6%. A high steady W3 flux can make that W3 wave very small in fractional terms. Across 14 eligible magnetic systems the sum of match probabilities was just **0.74**, almost entirely from AM Her. Even if every one carried that specific wave, fewer than one recovery would be expected in this idealization. Nondetections provide little leverage on how common such spectra are among magnetic binaries. The simulations condition on recorded scans and omit source-detection losses, intrinsic flickering, calibration errors and red noise.

## Nearby systems and the later decline

Separately, we examined the other three nearby white dwarf plus M dwarf systems in [O’Brien et al. (2026), Tables 1 and 3](https://doi.org/10.1093/mnras/stag1195). They were added after the initial plan and excluded from its Holm correction.

* **Wolf 1130** is an unusually useful brightness comparison. It is at 16.58 pc with W2 = 7.800, close to 16.28 pc and W2 = 7.784 for LHS 1817. Across 35 scans it gives W2 and W3 semiamplitudes of 0.79% and 1.31%. Its later W2 median is 0.53%. Its M subdwarf and more massive white dwarf differ from the target.
* **GJ 207.1** gives 0.81% and 1.80% over 12 scans. Both amplitudes are below two estimated errors. This active system has higher published X-ray luminosity than LHS 1817. W2 has partial saturation and a halo warning. No later W2 season passed the quality and coverage cuts.
* **G 203-47** has a 14.91-day orbit. The first W2 visit covered only 13% of it, too little to fit the harmonic reliably.

The [later comparison](decline.csv) in panel D requires at least five usable W2 campaigns and ≥80% median recovery of a 5.6% injected sine. This descriptive filter leaves 21 prespecified controls, Wolf 1130 and LHS 1817. For LHS 1817 the highest later amplitude was 2.52%. Its median noise-only amplitude was 0.52%. Subtracting the cosine and sine variance from each season's squared amplitude, then averaging and taking the nonnegative square root, gives 0.79% rms. AM Her retained 12 usable seasons and had a 13.30% median. Nine other seasons failed its phase coverage cut. LHS 1817 had a median later W2 magnitude of 7.830, only 0.046 mag fainter than in the first visit. Small mean changes between mission phases can reflect calibration and blending. NEOWISE cannot tell whether the W3 or W4 signal weakened.

## What a magnetic source would need to do

[Phase-resolved near-infrared spectroscopy](https://doi.org/10.1086/589179) independently establishes cyclotron emission in AM Her. [Harrison & Campbell](https://doi.org/10.1088/0067-0049/219/2/32) discuss a field near 12–14 MG for its W3 emission and possible free–free contributions at longer wavelengths. In such a field the cyclotron fundamental lies well short of W4. Even in the prototype polar we cannot attribute all four variable bands to one cyclotron region.

For narrow nonrelativistic cyclotron harmonics the central wavelength in µm is approximately 107.10 divided by the product of harmonic number and local field in megagauss. We scanned the [WISE photon responses](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html) using the photon yield per unit line energy. At a threshold of 20% of each band's maximum yield, W3 and W2 could sample harmonics 1 and 3 at 6.81–8.80 MG, or 1 and 2 over much of 10.21–13.20 MG. **If W4, W3 and W2 all originate in harmonics 1, 2 and 5, respectively, the overlap is 4.19–5.28 MG.** At 4.60 MG one would look for a common series near 23.3, 11.6, 7.8, 5.8 and 4.7 µm. Other assignments are available in [harmonic_windows.csv](harmonic_windows.csv), where n4 = 0 means no W4 requirement. These are passband coincidences. They predict neither line strengths nor beaming, and thermal broadening and a nonuniform field would change them.

[Band integration](physics.json) with [CALSPEC Vega](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits) gives two further checks.

* A smooth variable continuum proportional to frequency raised to the power 0.74 matches the W2/W3 amplitudes of LHS 1817. It would predict about 9.36 mJy at W1 and 2.39 mJy at W4. The all-scan fits give 1.78 ± 1.36 and 4.90 ± 1.57 mJy. W1 is especially sensitive to saturation and scattered light. This motivates spectroscopy to test for structure in the near infrared.
* Dividing each of the W2 and W3 sinusoidal photon signals by its maximum photon yield per unit energy gives a minimum **isotropic-equivalent scale** of about 4.7 × 10²¹ W for the integrated absolute spectral modulation. The filter overlap correction is negligible. This is 0.15% of the M dwarf's bolometric luminosity and about 1.9 times the noncontemporaneous published X-ray luminosity. Equating the scale to GM times mass flow divided by radius for a 0.6 solar-mass white dwarf with log g = 8 gives 8.4 × 10⁻¹⁵ solar masses per year at unit efficiency. The scale lies within the broad regime of [weak magnetic accretors](https://doi.org/10.1086/431969). Emission into other bands, low modulation efficiency, anisotropy and changing visibility prevent converting this to a measured accretion rate or a requirement for new power.

[Nearby optical observations](../redlight/findings.md) show less than 0.3% at the predicted phase, but were at least eight days removed. A repeat infrared bright state with simultaneous spectropolarimetry could test for harmonically related peaks and polarization tied to the same phase. The data here identify no magnetic field in LHS 1817, no unique emission mechanism and no evidence for technology.

## Checks and reproducibility

* [IRSA TAP](https://irsa.ipac.caltech.edu/docs/program_interface/TAP.html) supplied small cones in the All-Sky four-band and three-band single-exposure tables and NEOWISE. We propagated Gaia proper motion and annual parallax and used barycentric times. Inverse-variance averaging combines repeated frames within one scan. The [plan](protocol.md) specifies quality, period and selection rules. Zero points use the [Jarrett et al. convention](https://doi.org/10.1088/0004-637X/735/2/112). During the three-band interval W3 calibration changed rapidly. We recover each exposure's zero point from its count and magnitude pair, using max(count, 0) + 2σ for the upper-limit convention only. The measured signed count enters every fit.
* The joint statistic is the smaller weighted fraction of variance explained by fitted W2 and predicted W3. We permuted whole paired scan records with errors 9,999 times, refitting both bands. Holm adjustment covers the eligible controls conditional on the screen. Selection on fitted mean precision and nonexchangeable errors can affect these probabilities. [Permuting neighboring pairs of scans](blocks.csv) preserves short-term order and gives 0.0001 for AM Her. A frequency near the scan rate minus the orbital rate fits almost equally well in both stars. WISE alone cannot identify the physical clock.
* Adding [a detector-coordinate plane](detector.csv) leaves fitted W3 amplitudes of 10.90% in LHS 1817 and 41.38% in AM Her. Clean [first-aperture fits](aperture.csv) give 10.80% and 43.29%. The [nearest AllWISE neighbor](neighbours.csv) lies 9.52 arcsec from LHS 1817 and 24.60 arcsec from AM Her. The [spatial check](../shortwave/hosts/findings.md) places the variable W3 component near the binary. Coadd extent and halo flags, the large W4 beam and unresolved sources remain limitations.
* [AllWISE multiepoch photometry](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec3_1a.html) measures the same images at fixed source positions. We select one nearest coadd entry even across overlapping tiles. Strict cuts discard W2 for LHS 1817 because of the [halo flag](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) and leave a phase gap of 0.408 for AM Her. As a sensitivity check, admitting lowercase halo flags and dropping the profile chi-square cut gives [ratios](forced_pairs.csv) of 0.478 and 1.432 respectively. Neither reduction yields a control match. These are correlated remeasurements.
* [All band fits](band_fits.csv) include coverage failures and measured uncertainties. The phase epoch is BJD TDB 2458357.72859. Formal covariance is multiplied by the larger of unity and reduced chi-square. Each paired fit uses the average of the two scan times. Later seasons have no imposed common phase. The single-band injection uses 1,000 draws per cryogenic visit and 400 per later visit. Noise-only medians assume the quoted count errors.

Run in this directory with Python, NumPy, pandas, SciPy, Astropy, requests and Matplotlib. The first three commands rebuild the main inputs from public services. The AllWISE and bandpass checks also download small tables as needed. Cached downloads stay in the ignored cache directory. Each downloads table records a SHA-256 digest of normalized, sorted CSV records. The main and nearby single-exposure queries returned 43,781 rows, about 8.7 MB in normalized CSV. The complete raw archives are unnecessary.

~~~sh
python sample.py
python retrieve.py
python nearby.py
python analyze.py
python diagnostics.py
python robust.py
python forced.py
python neighbours.py
python physical.py
python plot.py
python verify.py
~~~

The last command checks the released tables offline, including an independent least-squares calculation of all 33 complex ratios from the [main](scans_four.csv) and [nearby](scans_nearby.csv) scan measurements. Earlier and later surveys have different calibrations and flags, so small differences from the separate target-only analysis are expected.
