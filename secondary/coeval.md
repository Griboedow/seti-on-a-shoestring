# Did W2 and W3 change together in 2010?

**There is a hint that the two bands varied together, with substantial sensitivity to the measurement method.** After correcting each image using other field stars, the two-source fit gives a correlation of 0.795. None of the 23 field stars reaches B's correlation on its own matched subset. The catalogue measurements give 0.607, with six field stars reaching B. The highest and lowest W2 image measurements both include missing pixels near the stellar core. The ten exposures cannot establish variability.

![WISE changes in two bands and paired comparisons on the same exposures](coeval.png)

## What survives changes of method?

The [comparisons](coeval_summary.csv) use stars within 1 mag of B in median W2, on at least six matching visits. Each count gives the number with correlation at least as high as B on the same visits. The listed correlation for B uses all ten. No such control has ten usable visits.

| Measurement | Raw correlation | Raw count | Field-corrected correlation | Corrected count |
|---|---:|---:|---:|---:|
| Catalogue fluxes | 0.587 | 6/23 | 0.607 | 6/23 |
| Catalogue divided by A | 0.396 | 11/23 | 0.665 | 6/23 |
| Two-source image fit, relative to A | 0.667 | 5/23 | 0.795 | 0/23 |
| Single-source image fit, relative to A | 0.743 | 10/23 | 0.831 | 1/23 |
| Catalogue W2 and two-source W3 image fit | 0.775 | 2/23 | 0.772 | 3/23 |

The corrected two-source result persists when removing a linear trend from each band (0.871, 0/23). Omitting a single exposure at a time gives 0.688–0.849. Restricting to controls within half a magnitude in W2 gives 0/8, and requiring at least eight visits gives 0/9. B's fractional scatter of 2.9% in W2 and 18.9% in W3 is smaller than the control medians of 3.1% and 49.2%. Many of the controls are substantially noisier in W3.

### Additional stress tests

We added these [checks](coeval_stress.csv) after seeing the field result.

* Among the nine controls within a factor two of B in median signed W3 signal-to-noise, none reaches the field-corrected two-source correlation. Three reach the catalogue result. With different sets of reference stars, the corrected two-source correlation ranges from 0.694 to 0.764 with 0/23 in each case. We used brighter stars (W2 7.7–10.7), stars within one magnitude of B and stars with at least six visits. Resampling the standard reference stars 2,000 times together across frames and bands gives the middle 90% of correlations from 0.485 to 0.852. This measures sensitivity to the reference set alone.
* Three visits have a non-finite pixel within two pixels of B's predicted W2 centre. These include the brightest and faintest corrected W2 ratios in scans 04200a and 04205b, with missing pixels 0.88 and 1.81 pixels away. Excluding affected visits at each tested star leaves seven visits for B. Its corrected two-source correlation falls to 0.558, with 0/6 matched comparisons. Only one of the six also matches the W3 signal-to-noise criterion.
* Simple [apertures](coeval_apertures.csv) on W3 combined with catalogue W2 change the field-corrected correlation to 0.653, 0.389 and 0.143 for radii of two, three and four pixels. The corresponding counts are 3/19, 10/18 and 9/15. Larger apertures admit more background noise. Using only complete two-pixel W2 apertures leaves six visits, with no field star sharing all six complete apertures in both bands.

The aperture fits require finite values in every contributing pixel, estimate partial pixels on a 12 × 12 grid and remove a clipped tilted sky over five to nine pixels. A WISE image pixel is 2.75″. The photometric zero point in each band is constant across the ten frames. These tests use no template from A. All methods use the same photons.

## What this test measures

The [local plan](coeval_plan.md) was saved before downloading the single-exposure field measurements. Its SHA-256 digest is `fc8362a4d80f7ccef741e2dba1172848dd75df3a5407ac2ad911345ce8c9cabd`. We had already inspected the W2 and W3 correlations of HD 202410 B itself. In particular we knew that mixing the catalogue W2 measurement with the W3 two-source image ratio gave an especially high correlation. This selection makes formal tail probabilities inappropriate.

The ten [WISE images per band](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_4b.html) span MJD 55318.015–55318.875. The [single-exposure source database](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_4ci.html) reports an upper limit in W3 magnitude at low signal-to-noise. We use its signed profile flux in detector counts, calibrated per frame against the median conversion for other clean detections at W3 signal-to-noise of at least five. W2 uses measured magnitudes with finite errors. We convert the two bands to arbitrary units proportional to linear flux. The tests use relative changes within each band.

We matched to [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3) within 1.5″ at epoch 2010.5. We used the G < 16 tile previously retrieved for the [deep W2 study](w2.md). Duplicate assignments in a scan were removed. The [source table](coeval_sources.csv) flags usable visits, with RUWE below 1.4, no Gaia NSS flag, positive frame quality, no known moving-object match and clear lunar and artifact flags in W2 and W3. We required a usable W2 flux, a signed W3 measurement and a positive W3 uncertainty.

The [image fits](coeval_images.csv) repeat the [original procedure](../companion/spatial.py) for each field star. On each exposure a shifted copy of A provides the stellar profile, with a second signed coefficient at the relative position of the southern neighbour of B. The second-source offset is the same detector vector for each star on a given frame. A tilted sky absorbs a local gradient. We also fit a single source. The full-frame two-source ratios at B agree with the 20 previous cutout fits to within 5 × 10⁻⁹. The comparison tests for common changes from the reference profile, detector sampling and local sky. The comparison stars have different backgrounds and few are as close to a bright star as B.

We measure Pearson correlations of fractional fluxes. Field corrections divide by the median trend of stars with median W2 between 7.7 and 11.5, at least three visits and positive median flux. We normalize each reference by its own median and exclude A, B and the comparison star under test. Each [comparison star](coeval_controls.csv) uses the **exact same exposures** and field correction as its paired test at B. Each star contributes once per variant. The variants share observations, so their ranks cannot be combined. The [target sequence](coeval_target.csv) also gives the change in correlation after removing each visit. A separate calculation removes fitted linear trends in time from both bands.

## Reproduce

For the catalogue and images use `python coeval_data.py` after the [W2 field query](w2.md#data-and-reproduction). That step requires the Gaia tile cached by `w2_data.py`. Then run `python coeval_aperture.py`. File identifiers and checksums from this run are in [coeval_inputs.csv](coeval_inputs.csv). Gator responses include dynamic metadata. To repeat the comparisons from the public tables, run `python coeval.py`, `python coeval_stress.py` and `python coeval_figure.py`.

This work uses data products from the Wide-field Infrared Survey Explorer, a joint project of the University of California, Los Angeles, and the Jet Propulsion Laboratory and California Institute of Technology, funded by NASA.
