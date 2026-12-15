# Methods and reproduction

## What was held back

The [D6 split](../colour/red_edge.py) was already known. The [D3 protocol](protocol.md) was published in `9f110e1`. The [forecasts](locked.csv) followed in `86f1da9`. The images were public and used for another purpose. The analyst here had checked only the D3 wavelength metadata and knew of an image with severe masking. All 69 [D3 images](d3_photometry.csv) then failed the initial mask requirement, including all 13 in the proposed index. The [wider fit](../binary/fit.py) also failed. We could not measure this index from SPHEREx.

The [archived-spectrum extension](extension.md) followed in `3cdc266` after inspecting catalogue metadata and other published indices. We opened the SpeX spectrum after that commit. The multi-line and sodium analyses were exploratory. The [repeat plan](repeat.md) and 40 held-out names were published in `e735ada` before collecting those spectra. The analyst did not use any results from the separate [field test](../edge/protocol.md).

## Comparing like wavelengths

- Start with [SPHEREx DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://doi.org/10.26131/IRSA662) measurements from [colour](../colour/photometry.csv). These are NASA, JPL and Caltech data distributed by NASA/IPAC IRSA. We used the same twenty-star [reference function](../colour/spectrum.py) and required at least three data points on each side of the D6 split. The synthetic version gives each control a model sampled at all its actual wavelengths and bandwidths. There can be a small nonzero contrast even for identical spectra because the reference is smoothed.
- Convert spectral densities to units proportional to Fν and take photon-weighted averages with weight T(λ) dλ/λ. T is a Gaussian with the reported bandwidth as its FWHM. The [archive guide](https://caltech-ipac.github.io/spherex-archive-documentation/spherex-data-products/) recommends the dedicated spectral calibration product for precision work. The image WCS-WAVE values used here are approximate. Testing a rectangular response and Gaussian widths from 80% to 120% probes the model sensitivity. Shifting the target coordinates by up to 5 nm in wavelength, with controls fixed, shifted together or shifted oppositely, leaves the [observed contrasts](wavelength.csv) at 3.49–3.72% and 3.97–4.08%. This does not test a wavelength-dependent flux calibration error.
- The [model grid](models.csv) includes 25 [Göttingen PHOENIX-ACES](https://phoenix.astro.physik.uni-goettingen.de/) spectra from [Husser et al.](https://doi.org/10.1051/0004-6361/201219058), and 48 related [STScI PHOENIX](https://ssb.stsci.edu/trds/grid/phoenix/) spectra. The latter are labelled BT here, after the [BT-Settl family](https://ssb.stsci.edu/trds/grid/phoenix/Allard13.pdf). The solar archive tag is `phoenixBTS11_15`. At −0.5 dex it is `phoenixAGSS2009`, with α enhanced by 0.2 dex and different sampling. Version and abundance changes are entangled. ACES includes [M/H] from −1 to +0.5 dex. Neither grid varies carbon and oxygen independently.
- The [stress tests](stress.csv) include a constant velocity offset of ±180 km/s and four trial phase offsets of a 125.33 km/s sinusoid on the [Winters et al. orbit](https://doi.org/10.3847/1538-3881/ab8d31). All give contrasts below 1% at log g = 5 and 3000–3500 K against a nominal synthetic reference. The spot examples mix 2600–3100 K and 3300–3600 K surface fluxes at fixed area-weighted T⁴. They omit magnetic effects, changing visibility and variability. For each model pair the broad D6/D5 colour uses directly sampled, unsmoothed spectra in both bands.
- We added a Planck approximation to the white dwarf using [O’Brien et al. Table 3](https://doi.org/10.1093/mnras/stag1195) and 16.28 pc. It changes the split by less than 0.005 percentage points. The other smooth components use the [WISE-based grey model](../ring/spectra.csv) or seven blackbodies scaled to the mean observed contrast using the pooled median red and blue ratios. Scaling assumes the reference star and the added component are steady.
- The observed M-band templates are [IRTF spectral library](https://doi.org/10.26131/IRSA634) M0–M4.5 dwarfs ([Rayner et al.](https://doi.org/10.1088/0067-0049/185/2/289), [Cushing et al.](https://arxiv.org/abs/astro-ph/0412313)) with at least 80% coverage in a [prior window](../secondary/irtf.csv). We require positive spectra with pointwise S/N above 4. We limit each pixel's support to 0.62 native steps on each side, then require at least 80% coverage in each synthetic passband. [Variants](irtf.csv) change the thresholds. Ground-based data have gaps and imperfect telluric correction. The templates include an unresolved pair.

## K-band spectroscopy

We used the longest wavelength order of [Newton et al. 2014](https://doi.org/10.1088/0004-6256/147/1/20), [MEarth SpeX archive](https://doi.org/10.26131/IRSA635) and [release notes](https://irsa.ipac.caltech.edu/data/IRTF_Extra/MEarth/docs/README.html). The pipeline orders are unmerged and already corrected for atmospheric transmission. A single order avoids a join in the colour. The [Table 6](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/147/20) velocity correction approximates the rest frame. The LHS 1817 header position agrees within 0.06 arcsec after proper motion. Comparisons are distinct catalogue names with one matching file, ordered by proximity in apparent Ks. Several are binaries. The strict check requires the exact header name and a propagated offset below 5 arcsec.

Compute the red-to-blue ratio of median Fνλ² minus one, using the [planned windows](protocol.md). All 13 passbands have at least 85% coverage in each of the 41 spectra. To check the order boundary, [resample models](mearth_models.csv) at the star's good native wavelengths at R ≈ 2000 before applying the same weights. The local depth is 1 minus the median Fνλ² ratio of 2.297–2.310 to 2.280–2.290 μm. Shifting by ±150 km/s gives 4.14–4.48% for LHS 1817. A [second survey](https://doi.org/10.1088/0067-0049/220/1/16) reports CO equivalent widths of 1.04 and 0.61 Å near 1.61 and 1.62 μm, versus medians of 0.865 and 0.68 Å in 140 stars within half a subtype. The two H-band features give mixed evidence. [Terrien Table 4](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/220/16)

For the [original comparison stars](matches.csv), propagate Gaia positions back to J2000 with linear proper motions and require a unique match within 2 arcsec and agreement in Ks within 0.05 mag. The Newton and Terrien samples overlap and share type calibrations. Metallicity estimates disagree. [Newton et al. 2016, §6.4](https://arxiv.org/pdf/1511.00957) explicitly flag an implausibly high estimate for LHS 1817. We use measured line strengths rather than assign that abundance.

## Molecular structure

Compute LTE line strengths at 3000 K from [Li et al. 2015](https://doi.org/10.1088/0067-0049/216/1/15) for ¹²C¹⁶O using the [ExoCross expression](https://doi.org/10.1051/0004-6361/201732531). In each band retain transitions above 0.3% of the strongest. The ACES spectrum has deep lines at those positions. Compare weighted line centres with flanks 30 km/s away. The maximum [alignment](alignment.csv) is at zero shift for both bands. In a separate [foreground experiment](foreground.csv), put cold gas at rest in front of this spectrum. Even the optically thin approximation at 4–30 K and 1.4 × 10¹⁶ cm⁻², the high end of [Burgh et al.'s sample](https://arxiv.org/abs/astro-ph/0611853), changes the median split by less than 0.014 percentage points. This is a scale comparison, with no measured gas column for this sightline.

Interpolate the 3200 K solar ACES spectrum across ±12 km/s around selected transitions. The log ratio of original to filled spectra, smoothed to R = 2000, supplies a template. Compare each log K spectrum on 2.270–2.400 μm to the median of the others. Regress the difference against that template and a quadratic continuum. A positive coefficient means deeper lines. [Velocity shifts](shift_check.csv) of the template put the peak within one resolution element of zero for the target and for the spectral change per Å of sodium strength in the first 40 controls. We independently integrated Na I using the Newton windows and obtained 8.68 Å versus the catalogue's 8.69 Å.

To probe scale only, deepen the same windows in the D6 model by the fitted coefficient times the difference between original and filled flux. [Variants](structure.csv) use 6–18 km/s and continuum degrees 1–3. The 12 km/s windows cover 33% of D6 model samples. Blends matter, and [displaced windows](interpolation.csv) sometimes have comparable effects. This experiment neither computes the atmospheric response to changing abundances nor predicts how the CO fundamental saturates. Calibration, changing activity and slope errors can also contribute.

## Run from this directory

Use the [repository requirements](../requirements.txt). The derived tables suffice for `python figure.py`. Rebuilding everything except the raw image fits requires about 80 MB of public spectra and catalogue requests.

```text
python collect.py
python predict.py
python unblind.py
python stress.py
python sensitivity.py
python mearth.py
python matches.py
python carbon.py
python structure.py
python repeat.py
python figure.py
```

For the optional image step, first reproduce the [binary image cache](../binary/findings.md), then run `python unblind.py --images`. The code verifies the archived image hashes. The stellar data manifests record [spectral ranges](sources.csv), [MEarth](mearth_sources.csv), [comparison files](match_sources.csv) and [repeat sample](repeat_sources.csv). Catalogue headers may vary between queries. No source spectra are redistributed.

The [ExoMol Li2015 data](https://exomol.com/data/molecules/CO/12C-16O/Li2015/) are [licensed by ExoMol](https://exomol.com/data/licence/) under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The line lists were filtered, weighted and used to generate the molecular diagnostics. Any adaptations of those data here, including the CO diagnostics, derived tables and chemistry figure, are shared under that same licence.
