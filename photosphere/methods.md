# Photospheric checks for HD 202410 B

The [protocol](protocol.md) and [standards](targets.csv) were published in `343eb5e` and `7caa2c8`. Only the comparison stars provide new SPHEREx measurements. We reuse B's [spectra](../secondary/methods.md) and the [WISE fit](../companion/findings.md). The [supplementary checks](checks_plan.md) followed initial archive results. Exposure-mode and calibration-transfer tests are exploratory.

## Independent checks

* [2MASS Atlas](https://irsa.ipac.caltech.edu/ibe/docs/twomass/allsky/allsky/) includes two same-night strips. One detection appears in the [supplementary table](https://irsa.ipac.caltech.edu/data/2MASS/docs/releases/allsky/doc/seca2_1c.html). We calibrate [apertures](apertures.csv) on nearby stars excluding B and sample [blank sky](sky.csv) at equal separation from A. Images share survey calibration. [DENIS](denis.csv) adds an independent instrument with no colour transformation. Sixteen earlier standards used [short Ks reads](read_modes.csv). Their [long-exposure apertures](https://irsa.ipac.caltech.edu/data/2MASS/docs/releases/allsky/doc/sec4_4d.html) exclude saturated measurements. [Field checks](mode_summary.csv) give no general correction.
* Predict infrared colours by robust regression on the nearest 600 of 84,522 [GCNS](https://doi.org/10.1051/0004-6361/202039498) stars using BP − RP, G − RP and absolute G. [Validation](validation.csv) holds out 1,000 optical neighbours. B's W3 uses A's measured magnitude and their fitted flux ratio. Field catalogue values retain possible blends. Tail counts describe this sample.
* [Gaia DR3 spectra](spectral_distances.csv) compare normalized shapes at 600–1000 nm. [DR4](gaia.csv) supports near-solar metallicity for A. B's spectroscopy has severe flags. We apply no extinction correction. [PHOENIX](https://ssb.stsci.edu/trds/grid/phoenix/) predictions use [bandpasses and Vega](grid_inputs.csv), Gaussian D6 channels and [empirical offsets](atmosphere_summary.csv). The metal-poor grid also differs in release and alpha enhancement. [Spot models](spots.csv) matching [G modulation](modulation.csv) shift D6/Ks by up to 1.75% across opposite phases. Mean coverage changes W3 by up to 9% at fixed BP − RP. Neither estimate bounds real variability.
* Across 360 [DR1 cutouts](manifest.csv), 19 of 20 standards have seven or more accepted [measurements](photometry.csv). Compare median flux ratios to the [smoothed reference](../colour/spectrum.py) at actual wavelengths. Each [control](omitted.csv) is omitted from its own reference. The same standards serve both releases. After [600 K injection](../secondary/forecast.py), 2/19 and 1/19 RP-scaled stars have residuals as low as B’s. One blended standard weakens the top-rank criterion. Removing suspect neighbours changes estimates by ≤0.12 percentage points.

## Reproduction

Use the [environment](../requirements.txt), [GCNS files](../twins/findings.md#reproduction) and repository tables. Run `python compare.py` for the published photometry alone. Full reproduction downloads about 1.4 GB of images to ignored scratch storage.

```text
python sample.py
python observe.py
python atlas_data.py
python atlas.py
python field.py
python modes.py
python transfer.py
python gaia_data.py
python gaia_data.py --xp
python astrometry.py
python grid_data.py
python atmosphere.py
python physics.py
python physics.py --d6
python compare.py
python figure.py
python checks.py
```

Preserve original manifests for `python checks.py --snapshot`. Fresh catalogue replies can differ.

This study uses ESA Gaia observations processed by the Gaia Data Processing and Analysis Consortium. The [2MASS project](https://irsa.ipac.caltech.edu/data/2MASS/docs/releases/allsky/faq.html) is a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center at Caltech, funded by NASA and NSF. We used data from the DENIS survey through CDS VizieR. The SVO Filter Profile Service supplied optical and near-infrared response curves. WISE data come from NASA's mission operated by UCLA and JPL/Caltech. The NASA/IPAC Infrared Science Archive distributes the [SPHEREx DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://doi.org/10.26131/IRSA662) images. This publication makes use of data products from the Spectro-Photometer for the History of the Universe, Epoch of Reionization and Ices Explorer (SPHEREx), which is a joint project of the Jet Propulsion Laboratory and the California Institute of Technology, and is funded by the National Aeronautics and Space Administration.
