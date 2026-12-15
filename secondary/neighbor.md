# Is the source south of HD 202410 B real?

**The red images give tentative support for a faint neighbour. Its position still fits the 2010 mid-infrared residual poorly.** The optical and infrared surveys cannot separate a galaxy exactly behind the star from light travelling with it.

The candidate is [Legacy Survey DR10](../twins/legacy.csv) object 4365 in brick 3189m285, at 319.1132085°, −28.50019381°. Its [fit flags](https://www.legacysurvey.org/dr10/bitmasks/) include a forced point-source model and a fitted shift exceeding one arcsecond. Its W1 measurement is masked. We therefore looked for a residual in independent images near this coordinate. These are exploratory tests. The original source and its apparent colours were known.

![Contrast surfaces from Pan-STARRS1 and VISTA and the existing WISE location profile](neighbor.png)

The first two panels show local point-source contrast after fitting the stellar halo at each trial position. Red indicates positive residuals. The third panel uses a different scale and origin, centred on the secondary at the WISE epoch. Yellow indicates a better fit to the original 12 μm excess. The symbols there assume stationary sky coordinates.

## What the different images show

* The largest mean residual in a 3″ square around the Legacy position is 0.2″ west and 0.1″ north in Pan-STARRS1 i, z and y, and 0.1″ west and 0.4″ north in VISTA Y, J and Ks. At the position selected by optical data alone, the three [VISTA ranks](cross_band.csv) are 2, 5 and 1 among 60 angles at the same radius. The peaks are extended toward the star. Residuals from a shared halo or diffraction structure could mimic a compact source.
* At the original coordinate, the [eight-band mean](joint_scores.csv) ranks first among 60 angles around the star. In ten similarly bright comparison stars with all bands usable, 5 of 600 angles score as high. Four of those ten stars have at least one such angle. Using only six redder bands leaves zero of 720 control angles that high, but that band choice was informed by the images. The angular samples overlap. These are descriptive controls, with no calibrated false-positive probability.
* At the VISTA peak the approximate Ks brightness is 18.44 Vega mag. The estimate is biased bright by selecting the peak. At the location predicted by Pan-STARRS1 it is 18.93 mag. Either position is consistent with a very faint object. A shift of a few tenths of an arcsecond affects the inferred flux substantially. The detector samples do not establish proper motion, shape or galaxy type.
* The [old W3 location surface](../companion/profile.npz) can test both peak positions without refitting WISE. Their [relative fit costs](old_cost.csv) range from 12.40 to 14.68, compared with 1.84 at the star. The range covers a stationary source and a source following the star, with the latter propagated from each survey epoch. A common motion is hypothetical. The costs depend on the assumed photosphere and the short W3 visit. They are unsuitable for assigning Gaussian significance.

## How red would a contaminant have to be?

At the original neighbour location, the [2010 image fit](../companion/findings.md) would require a source with W3 around 10.42 mag to reproduce the **entire** apparent excess by leakage. Adding translated stamps of real VISTA stars at 60 angles gives a [95% recovery benchmark](vista_tests.csv) of Ks = 18.50 mag at this separation. Here recovery means exceeding the largest measured point-source amplitude anywhere on the same circle. A compact source escaping this test would generally need Ks − W3 near 8 mag or redder. At 3.6″ the benchmark weakens to Ks = 17.70. Extended or variable sources need different tests.

In a local annulus of 150–1,800″, 55 of 57 [AllWISE–VISTA comparisons](field_matches.csv) at W3 ≤ 10.42 mag have a Ks ≤ 18.50 entry within 4″. Restricting to W2 − W3 > 1.5 leaves 21 of 22. At a 2″ radius the figures are 52 of 57 and 18 of 22. These counts require W3 S/N ≥ 5 and a clear W3 artifact flag. Crowding, fragmentation of extended sources, spurious matches and the small sample prevent a universal colour bound. A source at the new VISTA peak would have slightly different W3 leakage. The field count only illustrates the original hypothesis.

## A misleading change in the bright star

At the secondary itself, the VHS catalogue is fainter than 2MASS by 0.43 mag in J and 0.55 mag in Ks. Bright VISTA cores are flattened. The same catalogue trend appears in the [21 controls](vista_bright.csv) from the same tile. Using the wings from four to nine VISTA pixels, the ratio of wing counts to 2MASS flux for this star is 1.02 times the field median in both bands. There is no persuasive evidence for such dimming. The saturated centre also prevents comparable point-source limits at separations of about 1″ or less.

## Measurement details

The VISTA observation on 2014 August 22 contains two detector pointings in each band and the [combined images](vista_index.csv). The combined images reuse those exposures. VISTA Y, J and Ks have approximate angular resolution of 0.89″, 0.90″ and 0.84″. The [calibration](vista_calibration.csv) uses unsaturated stars in the same cutout. Median residuals against motion-propagated Gaia positions are 0.022–0.030″ after translation. The local flux calibration scatter is about 0.03–0.07 mag. The main measurement fits a Moffat profile, quadratic background and two radial halo terms. A cubic local sky is a check. The signed amplitudes in [the angle table](vista_angles.csv) are relative to a 16th-magnitude point source.

The [Pan-STARRS1 measurements](optical.csv) use the same local model with a larger fitting radius, 0.25″ pixels, field-derived widths and PS1 mean magnitudes. The independent location maps use a 0.1″ grid, measuring each contrast in units of 1.4826 times the median absolute deviation on its ring. Each band is clipped to ±3 before averaging. A PS1 stack spans several epochs. The approximate 2012.36 position uses the field catalogue's median epoch. The [joint controls](joint_angles.csv) use a common sky rotation in all bands, anchored on the measured bright star. Small differences from individual angle ranks arise from subpixel registration, the local coordinate transforms and the alternative centre measurements.

### Reproduce

Use the repository Python environment and the previous `companion` products. That analysis also supplies the AllWISE `data/field.tbl` cache from `companion/fetch.py`. From here run the following.

```sh
python vista_data.py
python vista_fit.py
python vista_field.py
python optical.py
python optical_field.py
python locate.py
python centres.py
python neighbor_figure.py
```

Based on data obtained from the ESO Science Archive Facility with [DOI 10.18727/archive/57](https://doi.org/10.18727/archive/57), VISTA Hemisphere Survey programme 179.A-2010(J). We used the [ESO TAP and SODA services](https://eso.org/cms/eso-data/programmatic-access.html) for the VIRCAM images and the [VHS catalogue](https://www.eso.org/qi/catalog/show/290). The prior VizieR cone returned no VHS rows. The direct ESO service supplied the local data.

Optical images and photometry use the [Pan-STARRS1 archive at MAST](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812201/Pan-STARRS1%2Bdata%2Barchive%2Bhome%2Bpage), [image cutouts](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService), [Chambers et al.](https://arxiv.org/abs/1612.05560) and [Flewelling et al.](https://arxiv.org/abs/1612.05243). Astrometry and comparison magnitudes use [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3) and [2MASS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/246/out). Data from these surveys remain subject to their providers' terms.
