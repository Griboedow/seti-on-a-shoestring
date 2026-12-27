# The first infrared exposure of the pair has a missing central pixel

**The W2 decline near the MEarth observations is unresolved.** A masked pixel lies 0.19 pixel from the predicted center of LHS 1817 on scan 63976a. The archived value is NaN. Estimating the lost light from other stars yields a smaller decline than the catalog. At a smaller aperture the direction changes. Tests on other stars show that the uncertainty in this correction alone can exceed the apparent signal.

![Three W2 images with masks and the observed change for each aperture](visit.png)

## What is actually missing?

On 24 September 2015, [two optical telescopes](../../outside/coincide/findings.md) measured declines near W2 scans 63976a and 63980a. An [orbital prediction](../night/findings.md) from the nine other infrared scans of the visit missed the catalog change by 4.33 log points. With a field correction the miss grew to 6.67. We knew these values when we [specified the pixel test](https://github.com/Griboedow/seti-on-a-shoestring/blob/70f43a6/resolve/visit/plan.md).

We retrieved all [13 W2 images and masks](images.csv) for the 11 scans on September 23–24. The [first exposure of the pair](https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/6a/63976a/065/63976a065-w2-int-1b.fits) contains a [static mask](https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/6a/63976a/065/63976a065-w2-msk-1b.fits.gz) value of 2 at the nearest pixel. [IRSA defines bit 1](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef) as generally noisy or unstable. No saturation bits were found in the [target stamps](stamps.csv.gz). The catalog can still fit a source profile to the surviving pixels.

Only one image has an entirely clean 3.5-pixel aperture. The [off-center correction](../detector/missing_plan.md) retains seven images covering six scans. The 90th percentile error in [62 tests of these losses](defects.csv.gz) was 0.72%. **The original rule excludes 63976a at every radius**, so it yields no pair measurement.

## Can we estimate the missing light?

A [separate follow-up](https://github.com/Griboedow/seti-on-a-shoestring/blob/61da52a/resolve/visit/core_plan.md) used the nearest 25 samples from other calibration stars in pixel-offset space to estimate what fraction of the source each masked pixel would carry. At 3.5 pixels the [estimated losses](responses.csv.gz) were 16.2% on 63976a and 2.0% on 63980a. These estimates permitted measurements of all 13 images. We used 127 calibrators seen at least four times to fit frame and detector response. The two duplicate scans differed internally by 0.08 and 1.37 log points after calibration.

We [imposed the first frame's missing pixels](mask_trials.csv.gz) on held-out bright stars with visible cores. Among 35 images of 25 stars centered within 0.35 pixels of the nearest pixel, the 90th percentile [absolute reconstruction error](mask_checks.csv) reached **2.18%**, above the planned 1.5% limit. Including detector coordinates in the neighbor search gave 1.86%. These tests measure only the effect of newly removed pixels. Reconstruction remains exploratory.

| [Measurement](contrasts.csv) | Pair change | Predicted by the other nine scans | Difference |
|---|---:|---:|---:|
| Catalog profile | −1.38 | +2.95 | −4.33 |
| Catalog plus field correction | −1.26 | +5.41 | −6.67 |
| Aperture radius 2 pixels | +0.40 | −0.13 | +0.53 |
| Aperture radius 3.5 pixels | −0.48 | +0.95 | −1.43 |
| Aperture radius 5 pixels | −0.53 | +2.13 | −2.66 |
| 3.5 pixels with detector-aware neighbors | −0.12 | +1.71 | −1.83 |

Changes are 100 times the natural log of the flux ratio. The same [two-harmonic regression](../night/reversal_plan.md) and catalog weights apply to every row. At 3.5 pixels, [raw sums and frame-only calibration](scans.csv) gave −0.44 and −0.59. The first cosine after detector calibration was −0.09, versus +1.16 in the catalog. This sign is sensitive to reconstruction.

[Scan 63961b](attribution.csv), which strongly affected the earlier forecast, is 0.12 points below the direct median and 1.56 points above the field-corrected catalog median. Its weight of +1.46 contributes −2.46 points to the forecast difference under this centering. Other scans also matter. In particular 63965b contributes −3.61 and 63973b contributes +1.63. Only the sum of contributions is independent of the chosen zero point.

## Limits

Of [ten held-out stars](comparison.csv) covering the pair at 3.5 pixels, seven had changes at least as negative. Only three supported a full forecast, short of the required ten. [Artificial decrements](injections.csv) of 0, 1.4, 4.33 and 6.67 log points in the second scan crossed the same fifth-percentile pair threshold in [1, 2, 5 and 8 of 10 cases](power.csv). Just one of the three residual tests crossed its threshold at every strength. Thresholds estimated from so few stars are unstable.

We cannot tell if the source faded slightly or if calibration and sampling account for the difference. These reductions share the same detector, masking and photon noise. This finding applies to one 2015 visit. It does not test the [much larger 2010 wave](../detector/findings.md).

## Reproduce

Run [`python run.py`](run.py), [`python verify.py`](verify.py) and [`python plot.py`](plot.py) offline with NumPy, pandas, Astropy, SciPy, requests and Matplotlib. The independent check reintegrates aperture areas by quadrature on the native target stamps with [saved missing-pixel fractions](fractions.csv.gz), then checks 30 contrast fits, the mask trial and recovery counts. The plot script also renders all 13 stamps in `scratch/gallery.png`.

For full extraction first run [`python download.py`](download.py), [`python pixels.py`](pixels.py) and [`python response.py`](response.py). The [measurement table](photometry.csv.gz) uses the [fixed comparison field](../../wings/stars.csv), [target motion and parallax](../../wings/shared.py), [native aperture sums](../detector/extract.py) and NEOWISE masks. [Individual frame results](target.csv) include detector-response factors. The archive images are from NASA/JPL-Caltech and IPAC.

[Both targets](../README.md) · [All results](../../RESULTS.md)
