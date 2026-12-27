# HD 107146 and a galaxy behind its debris ring

**The predicted dimming failed on the other side of the galaxy.** The fitted peak loss went from +6.2% in training to −12.3% on held-out pixels and dates. Only 40 of 720 injections at 25% peak loss survived. This test gives **no detection and no useful upper limit**.

![The 118 au curve moves toward the galaxy center. The real validation slope is negative, far below the threshold from shuffled dates.](shadow.png)

The white circle marks the 0.9 arcsec aperture. The dotted line divides the two sides. The curves show predicted ridge positions from March 2017 to May 2019 over the 2017 galaxy light.

## What moved

As HD 107146 moves across the sky, different parts of its debris disk cover a distant galaxy. [Van Sluijs et al.](https://arxiv.org/abs/1806.10532) studied 2004 and 2011 images and proposed monitoring extinction. The Hubble programs used here targeted this effect. Our [planned reanalysis](plan.md) asks if dimming along a specific track predicts later dimming on the opposite side. Dust could explain such a signal.

[ALMA ARKS I](https://arxiv.org/abs/2601.11708) supplies the disk orientation. We used the 118.07 au outer peak of the three-Gaussian description in [ARKS II](https://arxiv.org/abs/2601.13670). Those authors favor a power law with two gaps overall. Our 8 au width tests a hypothetical narrow component. Their measured outer width is 58.7 au.

The [JWST position of source C1](https://arxiv.org/abs/2601.02156) located the galaxy. [Gaia DR3](gaia.csv) proper motion and annual parallax predicted its shift relative to the star. The 2017 optical core required a common correction of +0.240 arcsec east and −0.032 arcsec north. Its [modeled distance](track.csv) from the star in the disk plane fell from 140.2 to 126.1 au. The ridge approached the center. A 10% peak loss would change the retained aperture flux by only about 2% between the 2017 mean and May 2019, before fitting backgrounds.

## What failed

We used 2017 as the reference, trained on the western side in March and July 2018 and tested the eastern side in December 2018 and May 2019. Negative slopes point opposite to dimming. They do not establish brightening.

| Check | Result |
| --- | ---: |
| Validation with rolls 1 and 4 | −11.6% |
| Validation with rolls 2 and 5 | −12.3% |
| Increase in squared prediction error | 13.7% |
| 99th percentile over shuffled dates | +37.1% |
| Date assignments at least as high as observed | 568 / 720 |

All [four fixed models](results.csv) worsened the validation prediction. Fitting backgrounds, flux scales and image shifts removed over 99% of the broad model's squared template amplitude. Its slope is unstable. [Nearby apertures](controls.csv) displaced 1.8 arcsec west and east gave validation slopes of +20.1% and +9.5% with a copy of the galaxy filter. These controls can include the galaxy outskirts. The western control had only three usable training pixels, so we skipped that fit.

The [recovery test](recovery.csv) permuted six observed backgrounds, adding modeled losses at the correct dates with fixed alignment, template, masks and threshold. Zero and reversed losses gave no flags. Neither 4% nor 10% passed on any ordering. At 25%, only 5.6% passed, far short of the required 80%. Shared references and changing diffraction patterns limit this check. The 720 orderings reuse the same six images. The earlier paper's sensitivity estimate concerned wider structures and a 2011 comparison.

## Reduction and checks

* [30 calibrated STIS images](images.csv) cover four target rolls and one HD 120066 reference per epoch. We scaled count rates by PHOTFLAM, omitted flagged samples, smoothed with a 0.8 pixel Gaussian and fitted a shifted reference outside the galaxy. We masked diffraction spikes and wedges, resampled at 0.05 arcsec, subtracted a local plane and registered each optical core. [Core shifts](alignment.csv) reached 0.13 arcsec. The local linear image transform and nominal stellar center limit absolute accuracy.
* Roll medians retained 994 of 1,009 aperture pixels with coverage in both roll pairs throughout. We multiplied the smoothed nonnegative 2017 mean by the change in Gaussian coverage. For each epoch and side we removed a plane, the mean profile and both spatial derivatives from data and template. We fitted one least-squares coefficient across each pair of epochs. Side assignment, masks and registration details were implementation choices. Registration can absorb real deficits. Injections started after registration.
* [Independent regression](verify.py) solves directly for all nuisance coefficients and explicitly inserts artificial losses into the images. It confirms the scores, date ranks and recovery counts using the same reduced data. ALMA and JWST supplied geometry only. All loss measurements used one Hubble passband.

## Reproduce

From the repository root with its Python dependencies installed, replay the reduced data offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python blind/shadow/measure.py
python blind/shadow/verify.py
python blind/shadow/plot.py
```

To rebuild from the archives, run these first. The optional catalog check falls back to the saved Gaia row if Gaia TAP is offline. The download checks SHA-256 hashes for about 127 MiB in ignored storage. Extraction rebuilds the registered residual arrays in `stamps.npz`.

```sh
python blind/shadow/catalog.py
python blind/shadow/fetch.py
python blind/shadow/extract.py
```

Based on observations with the NASA/ESA Hubble Space Telescope from programs GO 14714, 15221 and 15501 (PI Glenn Schneider), obtained from [MAST](https://archive.stsci.edu/) at the Space Telescope Science Institute. STScI is operated by the Association of Universities for Research in Astronomy under NASA contract NAS 5-26555. This analysis also uses [ESA Gaia](https://www.cosmos.esa.int/gaia) DR3 data processed by the Gaia Data Processing and Analysis Consortium.
