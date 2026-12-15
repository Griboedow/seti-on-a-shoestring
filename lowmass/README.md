# A second WISE epoch and a shorter-wavelength excess

**Gaia DR3 2981818948336660224 and its 6.1 arcsec neighbor together have more light near 5 µm than the published cool component predicts with a simple stellar calibration.** The center of light shifts toward the target at longer wavelengths. A separate 12 µm WISE visit is too noisy to establish persistence or fading. The emitting source could still be almost directly behind the star.

[Torlakcik (2026)](https://arxiv.org/abs/2609.12034) already reported the large W3 excess, its position in the four-band WISE images and approximate 300–350 K fits, with limitations from the optical and near-IR photometry. Our contribution is a differential SPHEREx measurement from 2025–26, a separate September 2010 W3 exposure set and sensitivity checks. The [first protocol](protocol.md) was fixed at commit `711d7df` before opening the spectral images. The additional tests are exploratory. [Data, methods and reproduction instructions](methods.md) accompany the results.

## September 2010 did not give a clear repeat at 12 µm

The [AllWISE processing description](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec5_1b.html) confirms that W3 came solely from the four-band mission. A second visit occurred while only three detectors were operating. The September data have shorter exposures and much higher thermal backgrounds. This [time check](september_plan.md) used the same fixed position and the same 14 local calibrators in both Atlas coadds.

| W3 measurement | March 2010 | September 2010 |
|---|---:|---:|
| Forced flux density | 7.50 mJy | 3.10 mJy |
| Scatter at 937 blank positions | 0.12 mJy | 2.11 mJy |
| Range after dropping each calibrator in turn | 7.48–7.59 mJy | 3.01–3.44 mJy |
| After registration from field sources alone | 7.50 mJy | 3.03 mJy |

The no-excess estimate of 2.07 mJy includes the entire catalog W3 flux of the neighbor, even though our central filter captures only part of it. With this allowance, 300 of 937 [September blank positions](wise_blanks.csv) returned at least as large a residual. The second visit failed the repeat test. The March measurement shares data with the published result.

The September value is 2.13 local scatter units below the AllWISE value of 7.60 mJy. Only 13 of 937 blank residuals were as negative as this difference. That comparison assumes fixed calibration and is a retrospective local count. One reference carries 54% of the calibration weight, and the estimated relative gain uncertainty from the background alone is about 10%. Blank scatter omits source noise and calibration errors. The evidence is insufficient to claim fading. [Profile widths and apertures](wise_summary.csv), [field measurements](wise_stars.csv) and [registration checks](wise_alignment.csv) give similar central values.

The [three-band WISE pipeline](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec7_2ai.html) independently processed the same September exposures. It fit [one source](wise_pipeline.csv) at 0.73 arcsec from the Gaia position and returned 9.459 ± 0.441 mag in W3, or about **5.21 ± 2.09 mJy**. Its signal-to-noise ratio of 2.5 applies to all the light. The excess over the two photospheres is only about 1.5 times the nominal error. The fit is poor in W1 and W2, as one might expect for the unresolved pair. The two W3 reductions must not be averaged as if they were separate visits.

![March and September WISE measurements and the September background distribution](return.png)

## Independent measurements at 4.45–4.98 µm

Gaia DR3 2981817264709476352 lies 4.6 arcmin away in the same exposures. The [two stars](stars.csv) have similar absolute Ks magnitudes (5.80 and 5.75), Gaia colors (2.20 and 2.13 in BP−RP) and model temperatures (3,768 K and 3,776 K). We measured the combined flux of the target and its neighbor to reduce errors from separating two stars about one SPHEREx pixel apart. The baseline scales the comparison spectrum by the summed 2MASS Ks light of the pair. This assumes both stars share the comparison color. The neighbor is bluer in Gaia.

| Measure at 4.45–4.98 µm, flux in mJy | DR1 | QR3 |
|---|---:|---:|
| Usable pairs / exposures in the wavelength interval | 28 / 34 | 16 / 30 |
| Published 301.7 K shape normalized to the reported W3 excess | 0.22 | 0.24 |
| Same normalization, 346.4 K | 0.49 | 0.51 |
| Measured median | **1.34** | **1.65** |
| Scatter across exposures | 0.46 | 0.68 |
| Aperture extraction from the same images | 1.27 | 1.78 |
| Substituting a fainter comparison star | 0.94 | 1.38 |

All 28 DR1 and 15 of 16 QR3 measurements exceed the 346.4 K expectation at their own wavelengths. These measurements share normalization and instrument errors. The [models](models.csv) use the actual sample wavelengths. Subtracting separately rounded medians can differ from the median residual. The catalog Ks errors alone correspond to about 0.2 mJy. Injections of the warmer spectrum recover about 100% under the adopted point-spread model. The two opposite observing orientations contribute 16 and 12 DR1 measurements. QR3 has only one orientation after requiring the comparison star to be covered and pass the masks. The two releases cannot establish time variability of the surplus. At the same W3 normalization the 450 K test spectrum comes closer at these wavelengths. That comparison alone does not establish a temperature.

![Differential SPHEREx measurements, simultaneous color test and sensitivity to calibration](spectra.png)

## How much is stellar calibration?

At 3.1–3.75 µm both releases also show about 1 mJy above the baseline. A constant change in scale is therefore worth testing. Transferring the normalization from this bluer interval reduces the median residual above the warmer forecast to 0.18 mJy in DR1 and 0.70 mJy in QR3. These estimates use only three and six blue measurements. A [stellar color correction](color_transfer.csv) based on the Gaia Catalogue of Nearby Stars increases the primary excess. The change of comparison star in the table shows why small errors on a mean would give a misleading impression of precision.

The [simultaneous color check](simultaneous_plan.md) drops 2MASS as a normalization. Detector D3 measured the field near 2 µm simultaneously with the selected D6 exposures. We used the pair-to-comparison ratio in D3 to predict the stellar light on detector D6. The [remaining surplus at 4.75–4.98 µm](simultaneous_summary.csv) is 1.16 mJy for 13 DR1 measurements and 1.58 mJy for six QR3 measurements. The warmer component would give about 0.57 mJy in each release. The QR3 sample is small and its scatter is 0.98 mJy. Changing the comparison star reduces the DR1 value to 0.79 mJy. These checks reuse the same D6 light.

## Which side of the pair is redder?

The preprint already found that the known neighbor was a poor match to the W3 images. We can test that alternative at shorter wavelengths about 15 years later. We [fixed the positions](blend_plan.md) using Gaia and the median offsets of field stars in each simultaneous exposure. The neighbor's share of the light fell from D3 to D6 in **all 19 integrations**, including both orientations in DR1. These measurements share calibration errors and the original free-position fits had already indicated a similar effect.

| Median change in the neighbor's share, percentage points | DR1 | QR3 |
|---|---:|---:|
| [Observed](blend_summary.csv) | −7.8 | −5.4 |
| Range of medians for [11 artificial pairs](blend_checks.csv) with constant relative color | −1.7 to +1.4 | −3.4 to +3.1 |
| Stellar color differences alone, approximate | −3.1 | −3.1 |
| Same colors and observed surplus on the target side | −6.6 | −7.1 |
| Same colors and observed surplus on the neighbor side | +8.8 | +12.0 |

The last three rows use broad-band stellar colors as a proxy for D3 and D6. The two stars have very different parallaxes (7.88 and 2.27 milliarcsec), so the word pair describes their alignment on the sky. These scenarios are conditional on the adopted comparison and the last two use the measured total light. The known neighbor has a different stellar spectrum, and imperfect detector profiles can move light from one star to the other. The artificial pairs use a model secondary, which makes the control easier than a real double source.

A [direct center-of-light check](moment_plan.md) uses the same pixels without fitting a profile. Its [median shift](moment_summary.csv) between D3 and D6 was 0.64 arcsec toward the target for 12 DR1 integrations and 0.30 arcsec in the same direction for five QR3 integrations. The medians keep this sign with three aperture sizes. The QR3 shift lies within the range of its field controls. At the largest aperture the scatter among controls exceeds both shifts. Taken together these tests disfavor assigning the short-wavelength surplus entirely to the known neighbor. They cannot resolve a closer blend.

![The change in light fraction and direct center-of-light shift toward the target](side.png)

## Two simple alternatives

After seeing part of DR1, we [specified](continuum_plan.md) two one-parameter spectra and [fixed the DR1 fits](continuum_fit.csv) before analyzing QR3 or target-field D3 data. A 346.4 K component plus an 8.7% stellar normalization change fits the training data better. A mixture of 301.7 K and 1,000 K with 13.4% of the excess W3 signal assigned to the hotter component predicts the two reserved comparisons better.

| Check | Scale change | Two temperatures |
|---|---:|---:|
| [QR3 mean absolute error](continuum_test.csv) over three band medians | 0.29 mJy | 0.20 mJy |
| [Simultaneous color median absolute error](continuum_color.csv) | 0.74 mJy | 0.45 mJy |

The two errors share D6 data. The difference is modest compared with changing the comparison star. Both spectra also give reasonable [nominal W4 values](w4.csv) compared with the already known 7.60 ± 0.17 mag measurement. The illustrative W4 calculation uses a 3,768 K photospheric tail anchored to the published stellar fraction at W3. It omits color-dependent W4 calibration systematics. None of these comparisons establishes two physical temperatures or identifies the emitter.

## Does the additional light move with the star?

The target moves almost perpendicular to the line joining the close pair, useful because an error in the light ratio moves the apparent center mostly along that line. In the [perpendicular position test](astrometry_summary.csv), a source stationary at the early 2010 position with 15% of the pair light should shift the fitted position by about 33–34 milliarcsec. The two cooler forecasts produce shifts of 5–11 milliarcsec. The measured offsets were +38 and +20 milliarcsec, while the dispersion of the median offsets of 11 control stars was 85 and 65 milliarcsec respectively. These data cannot distinguish a nearly aligned background source from emission bound to the star.

As a separate check, [Torlakcik](https://arxiv.org/html/2609.12034v1) notes that the AllWISE fitted motion of (+244, +81) milliarcsec per year differs from Gaia. The [NEOWISE short-band centroid](motion_summary.csv) did not continue this fast drift. Across [224 common detections in 21 visits](motion_visits.csv) in 2014–24 the differential fit gives about (−2.5, −11.8) milliarcsec per year compared with Gaia's (−5.3, −12.5). The two references disagree at the level of a few milliarcsec per year. The persistent offset of about 0.74 arcsec toward the neighbor is consistent with blending. The positional match could miss a separate source that moved out of the cone. This result applies only to the joint W1 and W2 detections. W3 was unavailable.

## What did NEOWISE see in the intervening years?

The [strict 4.6 µm aperture test](history_plan.md) produced **no usable visit**. Nine of 326 target detections and four comparison detections passed the 13.75 arcsec aperture requirements. None passed on the same frame. The closest target observation was 12.23 days before the start of 2021-02-25 UTC, so there is no contemporaneous test of the reported optical dip.

Allowing the [bad-pixel aperture bit](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) after seeing this attrition gives 255 paired measurements in 21 visits during 2014–24. The [visit medians](history.csv) were 9.7–18.6% above the Ks transfer in W2, with a median of 14.7%. The first and second halves of the calendar year have medians of 14.6% and 15.7%. The 11 arcsec radius gives 12.4%, the fainter reference at 13.75 arcsec gives 9.3%, and W1 gives 6.8% with the main reference. Flagged measurements and differing aperture losses can bias all visits. This relaxed comparison cannot establish stability.

## Interpretation

The strongest new result is a redder spectrum on the target side of the pair than expected from the simple reference-star calibration and the cooler W3 fits. A range of dust temperatures, a stellar color or calibration mismatch and a much closer unrelated source remain viable. These data offer no evidence specific to technology. Higher-resolution imaging around 5 and 10–12 µm with accurate relative positions could test whether both excesses come from one source and whether that source follows the star.
