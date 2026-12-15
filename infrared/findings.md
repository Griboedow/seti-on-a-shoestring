# Moving thermal sources in public infrared surveys

**No credible technosignature survived the checks.** This search tests a specific hypothesis. An unresolved source dominated by a single opaque radiator at 180–1,200 K might have appreciable proper motion and a smooth blackbody spectrum. Selection used infrared measurements and motion. It did not require a Gaia entry, a visible star, or a J-band detection.

## How a near-perfect match failed

**SIMP J013656.57+093347.3** gave the closest WISE match in the local sample. Its W1 and W2 magnitudes imply a blackbody colour temperature of 972 K. The resulting W3 prediction was 9.733 mag, in close agreement with the measured 9.738 ± 0.048 mag. The independent J-band prediction was 18.52 mag. The measured value of 13.25 mag is **128 times brighter** in flux. [JWST spectroscopy](https://doi.org/10.3847/2041-8213/ad9eaf) supports clouds, hot spots and changing atmospheric chemistry.

![A comparison of WISE colours and held-out J photometry](color_test.png)

| Sample | Selected | Usable W3 | WISE-compatible among these | Both W3 and J | Compatible including J among these |
|---|---:|---:|---:|---:|---:|
| Individual component rows of the [20 pc census](https://exoplanetarchive.ipac.caltech.edu/docs/20pcCensus.html) | 246 | 46 | 25 | 45 | 0 |
| [AllWISE 2014](https://doi.org/10.1088/0004-637X/783/2/122), [AllWISE 2016](https://doi.org/10.3847/0067-0049/224/2/36) and [NEOWISE 2016](https://doi.org/10.3847/0004-637X/817/2/112) | 120 | 29 | 22 | 28 | 0 |
| [New unTimely candidates, 2025](https://doi.org/10.1051/0004-6361/202452011) | 65 | 0 | — | 0 | — |

These samples overlap. For 233 of 246 selected census objects, the source table lacks Gaia G, which does not establish absence of an optical counterpart. The published motion catalogues contained 57,023 distinct AllWISE names. Of 264 red entries or entries missing a W1 uncertainty, 260 matched the exact name within 1 arcsecond in [AllWISE](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/328/allwise). Among the 120 quality-selected objects, 114 had at least one usable extra band. Only WISE J0521+1025 passed the fit to all usable measurements. Its historical J entry was a limit. The 20 pc census lists J(MKO) = 14.83 ± 0.01 mag and flags WISE contamination. [Spectroscopy](https://arxiv.org/abs/1307.2722) identifies a T7.5 dwarf.

Raising the temperature ceiling to 2,000 K admits four rows with both J and W3. These correspond to three known objects, the unusually red [WISE J1738+6142 and 2MASS J2244+2043](https://doi.org/10.1088/0067-0049/205/1/6) and [HN Peg B](https://doi.org/10.3847/1538-4357/ac1418). This sensitivity check illustrates why the trial temperature range matters.

## Looking below the W3 catalogue threshold

Of 258 new unTimely objects, 65 passed selection. All 44 with usable J photometry failed the blackbody test. For all 65, forced photometry used archived [unWISE](https://unwise.me/) W3 images at 12 μm and positions propagated from 2016.0 to 2010.5. We used a 3-pixel aperture radius (8.25 arcseconds), a 5–8 pixel sky annulus and robust noise from offset apertures. The median enclosed fraction from 24 [WISE calibrators](https://doi.org/10.1088/0004-637X/781/1/4) was 0.551 with a median absolute deviation of 0.019. Maximum individual signal-to-noise was 2.92.

For 58 sources whose W1/W2 temperature fell inside the grid, a zero-intercept inverse-variance weighted fit of measured versus predicted W3 flux gave a scale factor of 0.156. Eight sky controls shifted by 14 pixels in one or both coordinates yielded scales from −0.014 to 0.251. Two controls exceeded the on-source result. There is no secure stacked detection. The object bootstrap in [stack.json](stack.json) omits background systematics and prediction uncertainty.

**The 21 objects without usable J measurements remain inconclusive.** None would have an expected W3 signal-to-noise ratio of five even under the nominal model. The highest prediction was 3.54 for CWISE J045456.23−742522.6, measured at 0.65. Limited sensitivity supplies no positive evidence of technology.

## Methods and limitations

Selection required W1 − W2 ≥ 0.6 mag, W1 ≥ 8 mag and W2 ≥ 7 mag. Accepted uncertainties were at most 0.22 mag. The local sample required parallax and motion above five times the corresponding error and no WISE contamination flag. unTimely candidates required motion at least five times its error. Historical surveys provided the motion classification. AllWISE photometry was filtered for blending, extension, contamination and poor profile fits. Some parent surveys relied on 2MASS, reducing sensitivity to very cold sources. Limits were excluded from the fits. Objects with a faint or missing W1 measurement, several temperatures, pronounced spectral features or small angular motions can evade this search.

Planck spectra were integrated against [WISE photon response curves](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html) and [SVO J filters](https://svo2.cab.inta-csic.es/theory/fps/) relative to [CALSPEC Vega](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). J uses 2MASS or a WFCAM approximation to MKO. Error floors of 0.03, 0.03, 0.05, 0.12 and 0.15 mag in W1, W2, W3, W4 and J, respectively, were added in quadrature. A common temperature and normalization had to fit each usable band within three of these adjusted errors. The compatibility score is the smallest such error multiplier. This screening tolerance does not give a probability of technology. W1/W2 point predictions in the audit tables are clipped to the model grid.

## Reproduction

Run these commands in this directory with NumPy 2, pandas, requests, Astropy and Matplotlib installed. The scripts reuse cached inputs and download missing observations. If the cache is absent, public catalogue queries may take several minutes.

~~~text
python fetch.py
python analyze.py
python cutouts.py
python checks.py
~~~

[fetch.py](fetch.py) records the VizieR catalogue identifiers, requested columns, matching criteria and filter URLs. [cutouts.py](cutouts.py) constructs public unWISE cutout URLs for all 89 fields. The [input checksums](data.sha256) document the local snapshot. VizieR embeds query timestamps in its headers, so a fresh request may change the raw checksum. See the [local census](local_screen.csv), [motion sample](motion_screen.csv), [unTimely sample](untimely_screen.csv), [W3 measurements](forced_w3.csv), [warm control](hotter_control.csv) and [counts](summary.json) for the numerical audit trail.
