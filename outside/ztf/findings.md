# Two near misses between ZTF and W2 at LHS 1817

**Palomar saw LHS 1817 about six minutes before one infrared scan and twelve minutes before another.** Both optical detections are unsaturated. Neither W2 measurement is unusual within its observing visit. There are too few close pairs to test whether optical and infrared changes track each other.

## What was observed

We compared the [289 later W2 scan times](../../floor/target.csv) with 1,040 [public ZTF images](images.csv) spanning March 2018 to February 2024. The moving target and a [fixed comparison star](../../energy/xrt.py) lie inside every retained detector footprint. The table counts distinct W2 scans with a nearby observation. Counts in parentheses give distinct ZTF exposures. One optical exposure can fall within a day of several scans.

| ZTF data | Within 15 min | Within 1 h | Within 1 day |
|---|---:|---:|---:|
| Science image | 2 (2) | 7 (11) | 117 (40) |
| Clean target light curve | 1 (1) | 2 (4) | 35 (12) |
| Clean comparison light curve | 1 (1) | 5 (7) | 99 (30) |

The table uses **scan means**. The closest ZTF midpoint precedes the mean of scan 20966r by **5.794 minutes**. Its [individual W2 frames](../../phase/neowise.csv) 79 and 80 followed by **5.703 and 5.886 minutes**. Allowing 30 s for ZTF and [7.7 s for W2](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec1_3.html) leaves a minimum gap of **323 s**. Scan 14567r has one frame, 198.

[Nearest exposures](nearest.csv) use image OBSJD plus half the integration. Although the [ZTF supplement §13.1](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_explanatory_supplement.pdf) describes light-curve timestamps as midpoints, every matching MJD returned by the public API agrees with the image **start** to 0.01 s. The four downloaded science headers confirm the midpoint calculation. Using the starts shifts the two closest offsets by just 15 s.

## Recovering the missing measurement

The [initial plan](plan.md) selected detections within 1.5 arcsec of the moving position, zero catalog flags, chi ≤ 4 and 0 < magnitude error < 0.1. Of 475 g, 541 r and 24 i footprints, the [target light curves](measurements.csv) yielded 214, 245 and zero positional matches, of which 177, 223 and zero passed. The fixed star gave 419, 526 and zero matches, with 357, 492 and zero clean. There were 910 images below the INFOBITS threshold of 33554432.

The target light curves end in April 2020, while the comparison continues into February 2024. The first [close g measurement](encounters.csv) is 2.02% above its 34-point local baseline in log flux, against a 1.58% scale. The comparison fails the error cut there. Its r point in September is 1.94% above baseline against 8.25% scatter, but the associated target row is missing.

Following the [recovery plan](recovery_plan.md), we retrieved the [single-exposure PSF catalogs](sample.csv) directly. They contain **both** target detections within 0.13 arcsec of the moving prediction, flags zero and chi below 0.64. The [pixel masks](masks.csv) show zero saturated core pixels in either encounter. Even the sharper r image peaks at 50,249 counts versus its recorded saturation level of 57,833. The gap in the associated series is consistent with difficulties following a fast-moving source. Only the examined images have confirmed saturation status.

| UTC date | ZTF before scan mean | W2 scan | W2 relative to visit | Adjusted optical change | Optical scale |
|---|---:|---|---:|---:|---:|
| 2020-02-27 | 11.75 min | 14567r | +0.28% | g +2.31% | 1.51% |
| 2020-09-23 | 5.79 min | 20966r | +0.41% | r +1.16% | 2.39% |

Each W2 visit had 14 scans, with scaled median absolute deviations of 1.99% and 1.15%. The [optical contrasts](recovery.csv) are 100 times log-flux shifts. We corrected each exposure with the median shift of 20 or 17 nearby stars of comparable brightness. The target had 30 and 29 clean baseline exposures 1–90 days away. The scale takes the larger of 1.4826 times the median absolute deviation and formal uncertainty. The fainter fixed star alone lacked either a clean encounter or 15 clean baseline exposures in the direct catalogs.

The direct g magnitudes differ from the associated light curve by a median −0.0174 mag with 0.00031 mag robust scatter over 31 shared epochs. Positions agree. We kept each reduction on its own baseline. The two optical changes point in the same direction as W2, but the larger is only 1.53 times its scale. Even with independent errors and a known +0.6% optical signal in both bands, the combined signal-to-noise estimate is **0.47**. The [planned](plan.md) 12-night gate fails. No correlation was fitted.

## Reproduction

Run `sh replay.sh` here with Python, NumPy, pandas, Astropy, SciPy and requests. It uses the saved tables and independently checks the timing counts, mask summaries and comparison-star subtraction. Run `sh replay.sh --archive` to rebuild from [IRSA light curves](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html), [science metadata, image cutouts and catalogs](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html). Downloads are cached under `scratch/`. Public Zwicky Transient Facility observations come from the Samuel Oschin Telescope at Palomar Observatory via NASA/IPAC IRSA.

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
