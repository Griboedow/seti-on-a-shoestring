# Where does the extra light near HD 202410 come from?

**The known faint neighbour is unlikely to explain the entire 12 μm excess of Gaia DR3 6790307118467895040.** Re-fitting the original WISE exposures places the extra light closer to the star. The signal is weaker in the second half of a single 0.86-day visit. A nearly coincident background source, an instrumental effect and ordinary circumstellar dust remain plausible. There is no evidence specific to technology.

![Native WISE fits near the companion and the individual exposures](location.png)

## A prediction that separates two possibilities

The [Gaia DR3 astrometry](astrometry.csv) of this 65 pc companion predicts motion of 66.3 milliarcseconds per year. Its radial velocity differs from HD 202410 by 3.00 ± 2.98 km/s, consistent with the wide-pair interpretation. The predicted positions below neglect annual parallax of about 0.015″ and orbital curvature.

| Epoch | Right ascension | Declination | Motion since 2010.5 |
|---|---:|---:|---:|
| 2010.5 | 319.112907° | −28.498825° | 0.00″ |
| 2026.5 | 319.113194° | −28.498979° | 1.06″ |
| 2030.0 | 319.113257° | −28.499012° | 1.29″ |

If a stable 200–600 K blackbody travels with the star and supplies the fitted excess, it should add roughly **0.77–0.99 mJy at 12.8 μm** at the [moving position](positions.csv). A stationary source exactly aligned with the star in 2010 would instead lie 1.10″ west and 0.67″ north of its 2030 position. Resolved measurements near 12.8 and 21 μm can test position and colour together. A missing excess at both positions would undermine the stable-emitter assumption. Motion with the star would still allow dust.

## Measuring the neighbour's contribution

The [wide-pair study](../twins/findings.md) found an apparent +0.327 mag Ks − W3 residual and a [Legacy Survey DR10](https://www.legacysurvey.org/dr10/catalogs/) source 5.02″ away at the WISE epoch, assuming that neighbour is stationary. We retrieved [native WISE W2 and W3 images](https://irsa.ipac.caltech.edu/ibe/docs/wise/allsky/4band_p1bm_frm/) from the ten usable four-band exposures. The bright primary, 44″ away, supplies the point-source template on each exposure. We fit at both positions simultaneously with a separate sloping sky for each image. These are new fits to the original photons, so they cannot confirm long-term persistence.

All flux ratios below are relative to the primary in W3. The adopted photosphere comes from the earlier colour-matched field model.

| Quantity | Ratio |
|---|---:|
| Expected companion photosphere | 0.07145 |
| Catalogue / one-source image fit | 0.09656 / 0.09668 |
| Two-source image fit, companion / neighbour | 0.09207 / 0.01056 |
| Robust pixel fit, companion / neighbour | 0.09326 / 0.01090 |

Only 44% of flux at the neighbour position projects onto the one-source stellar template after fitting the sky. Explaining the entire apparent excess via this mechanism would require a neighbour ratio of 0.0578, about 5.5 times the value in the two-source fit. The [position scan](profile.csv) places the best additional source 0.50″ west and 0.50″ south of the star. Fixing it at the star increases the fit statistic by 1.84, compared with 15.33 at the known neighbour. These are relative fit costs. Template noise, undersampling and the assumed photosphere preclude a calibrated significance.

## Stress tests and limits

* The [robust fit](robust.csv) gives a stellar residual of +0.289 mag after fitting the neighbour. The first and last five frames give +0.431 and +0.135 mag, respectively. The second half alone hardly distinguishes the two positions. Resampling all ten frames gives a 95% interval of 0.0796–0.1052 for the ordinary two-source stellar ratio. This omits common systematics.
* The W2 ratio is 4.9% above the catalogue value. Raising the assumed W3 photosphere by 5% reduces the neighbour's relative fit cost to 9.88. The plot's orange band illustrates ±5%. Error bars use local pixel noise only.
* Three of 75 nearby [sky controls](sky_stress.csv) appear brighter than the residual in ordinary fits. Each has one extreme frame. None reaches the target under either a Huber pixel loss or the median over frames. The sky positions share images and some fit pixels. The controls were examined after selection.
* In the 150–1,800″ annulus, 237 AllWISE entries have W3 at least as bright as the fitted extra component (11.47 mag) with S/N ≥3. Uniformly scattering these entries gives [0.000295 expected coincidences](alignments.csv) within 2″ per position, or 0.23 over 780 equivalent trials. The 780 original stars have different backgrounds and detection thresholds. Catalogue incompleteness, blending and the post-selection radius prevent a false-alarm interpretation.
* [Thermal predictions](thermal.csv) integrate [WISE photon responses](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html) against Planck curves relative to [CALSPEC Vega](https://ssb.stsci.edu/cdbs/calspec/alpha_lyr_stis_011.fits). For a 3,400 K approximate photosphere, 125 K and 150 K excess models predict 2.05 and 1.29 times the [AllWISE W4 upper limit](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html). W4 has S/N 1.2. The predictions assume the full robust residual and omit red-source calibration corrections and spectral features. No precise temperature follows.

## Reproduction

Use the [wide-pair environment](../twins/findings.md#reproduction) and its saved `targets.csv`, `legacy.csv`, `exposures.csv`, `gaia.csv` and `allwise.csv`. Run the following in this directory.

```sh
python fetch.py
python spatial.py
python location.py
python robust.py
python predict.py
python figure.py
python check.py
```

The scripts download small cutouts and catalogues to the ignored `data/` directory. [Input hashes](inputs.json) record the original capture. Archive headers and timestamps can change. Gaia data come from [VizieR I/355](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3). AllWISE queries use [IRSA Gator](https://irsa.ipac.caltech.edu/applications/Gator/). Four additional VizieR survey cones returned no rows and supply no physical constraints.
