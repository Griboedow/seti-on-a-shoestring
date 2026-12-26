# LHS 1817 in two radio surveys

**The four 3 GHz observations allow both an orbital wave and a decline over time.** The brightest visit included the predicted phase of the 2010 infrared maximum. The faintest included the opposite phase. Those visits also happen to be the first and last, eight years apart. A flare during the first visit could produce much the same result. Independent LOFAR observations disfavor one persistent radio spectrum. No measurement requires technology.

![VLASS peaks by year and orbital phase, and separate low-frequency measurements against the fixed prediction](spectrum.png)

## Did the infrared clock predict the radio brightness?

[Croft, table 2](https://arxiv.org/abs/2611.31943) identified **G 249-36**, Gaia DR3 1005873614080407296, as a variable, co-moving VLASS radio star. This is LHS 1817. The published first flux was 9.36 mJy. [SRSC v2](https://arxiv.org/abs/2612.12280) includes the first two VLASS dates as SRSC 00105. Our [prediction](plan.md) concerns the phase of a persistent radio component.

| Date | Cycles from the 2010 W2 maximum | VLASS 3 GHz peak (mJy) | Offset from Gaia position |
|---|---:|---:|---:|
| 2017 Nov 7 | 0.761–1.030 | 9.74 ± 0.13 | 0.04″ |
| 2020 Aug 4 | 0.661–0.735 | 2.37 ± 0.17 | 0.11″ |
| 2023 Feb 13 | 0.285–0.359 | 2.16 ± 0.14 | 0.15″ |
| 2025 Dec 11 | 0.496–0.572 | 1.25 ± 0.17 | 0.35″ |

The times span **whole image scans**. Each source need only have contributed during part of the interval. We used barycentric times and the joint [spectroscopic orbit](../../epoch/findings.md). The [peaks](peaks.csv) come from fits at fixed positions propagated with proper motion and parallax. The offsets use separate free-position fits. Errors in the table give local noise only. The VLASS beams were about 2–3″ across. They cannot resolve this binary.

A sinusoid with mean 5.0 mJy and semiamplitude 4.2 mJy peaking at the infrared maximum intersects all four [allowed ranges](orbit.csv). So does a first-visit flare above a constant 1.8 mJy. Even the measured central values decrease monotonically. A common sinusoid misses the four central values if errors are ignored. The [full uncertainty check](joint.csv) allows some nonnegative sinusoid of the predicted phase in 3,991 of 3,996 paired clock resamples, or 3,166 with the calibration allowance halved and two noise scales instead of four. These are counts of **compatibility**, with the most favorable time and amplitude at each trial. The planned pairwise bounds constrain no useful fraction of the first peak. The joint fit and examples are exploratory.

* We divided Quick Look map peaks by 0.85 for the first visit and 0.92 thereafter. Alternate Single Epoch reductions of the same observations give 2.15 and 1.90 mJy for visits 2 and 3. With these replacements 3,895 draws allow the wave.
* Among [ten bright field maxima](field.csv) selected in the first image, the median last/first ratio was 0.95 and the smallest was 0.62, versus 0.13 for the target. Offsetting a simulated source by 0.5″ retained at least 92% of its peak. These checks argue against a simple calibration or astrometric origin for the decline. The first-visit selection and small comparison sample preclude a population rank.
* Visits at the same orbital phase in different years, or a full orbit sampled repeatedly on consecutive days, could distinguish time variation from viewing geometry. The present points cannot.

## Does the spectrum continue down to 145 MHz?

A steady 0.50 mJy contribution at 3 GHz with flux density proportional to frequency raised to −0.7 [predicts](low_plan.md) 4.16–4.18 mJy. All three [LoTSS DR3](https://doi.org/10.1051/0004-6361/202557749) pointings give much less. The frequency comparison assumes a persistent component. The radio surveys were not simultaneous.

| Pointing | Contributing dates | Fixed-position flux (mJy) | Upper envelope (mJy) |
|---|---|---:|---:|
| P089+59 | 2019 Dec 12 | 0.23 ± 0.13 | 1.09 |
| P094+59 | 2022 Dec 24 | 0.16 ± 0.22 | 1.46 |
| P091+62 | 2023 Jan 4 and Jun 29 | 0.63 ± 0.10 | 1.47 |

The [envelopes](low.csv) allow the highest fit within 2″, four local noise scales and 25% attenuation. A 4″ search raises the largest to 1.53 mJy. Three [nearby comparison peaks](low_field.csv) differ from the mosaic by at most 1.71″ and 14% in brightness. In each pointing, inserting the steep prediction at 75% response and 2″ displacement cleared five noise scales at all 432 test locations. Inserting a flat 0.50 mJy component cleared the same cut at only 2–21 locations. Low-frequency absorption, a turnover, variability and a weaker steady source remain possible.

The [catalog](sources.csv) already lists **ILTJ060530.27+604904.1** with peak 0.439 ± 0.071 mJy/beam, about 0.4″ from the January 2023 position. The separate **ILTJ060534.69+604856.0** lies at the [nearby Swift field source](../../energy/findings.md), about 33″ away. The DR3 mosaic and catalog share data with the pointings. In a [local annulus](density.csv) from 1′ to 30′, 889 catalog entries give 0.0011 expected per fixed 2″ circle for a uniform background. This scale ignores selection, clustering and uncertainty in observation times. The positional match is suggestive. The 6″ images do not establish proper motion.

## Was there a polarized burst or optical flare?

The strongest 145 MHz feature is in a **combined** pointing. Its [two original visits](pointings.csv) have independent undeconvolved intensity and circular polarization planes in the [SURF archive](https://repository.surf.nl/records/yrcx7-62h44). The previous [V-LoTSS catalog](https://arxiv.org/abs/2212.09815) covered the DR2 sky, with the closest DR2 mosaic center 15.7° away.

* At the moving position shifted by the median reference offset (−1.22″ east, +0.89″ north), January and June total intensity peaks give 4.5 and 1.3 local noise scales. Stokes V gives **2.0 and 0.2**, reaching at most 3.1 within 2″. A [repeated polarization signal](circular_plan.md) failed the five-scale cut. Injecting signed 0.55 mJy beams reached that cut in only 114/616 and 113/616 tests. [Reference intensities](iv_field.csv) recovered 69–86% of corresponding mosaic values. The absolute scale and point spread function in these raw planes are uncertain. The [measurements](iv.csv) give no reliable polarization fraction.
* [Two-minute TESS data](flares.csv) covered the December 2019 and January 2023 windows. Neither showed a flare above the jointly required thresholds in two consecutive measurements. Closely spaced high points occurred in 6/66 and 5/49 eight-hour comparison windows in those sectors. In both covered windows all 238 synthetic 2% rises lasting four minutes before decay were recovered, versus 29 and 21 at 1%. These were inserted after detrending. Neither alternate window starting at the listed epoch showed a flare either. December 2022 fell in a gap and June 2023 lacked coverage. The TESS test cannot exclude shorter or weaker flares, nor a burst faint in optical light.

## Reproduce

Use the [project environment](../../requirements.txt) here. The archived tables suffice for `python verify.py`. For a full rerun use the following order.

~~~sh
python retrieve.py
python measure.py
python orbit.py
python lotss.py
python spectrum.py
python catalog.py
python polarization.py
python circular.py
python flares.py
python figure.py
python verify.py
~~~

[VLASS maps](images.csv) are served by CADC. [LoTSS cutouts](lotss.csv) use the published field scale factors. Scripts request only the required rows of large FITS images or [archived planes](iv_images.csv) via HTTP byte ranges. SURF may need to stage a file. The four observation identifiers in the three pointings are distinct. Catalog queries use [ASTRON](https://vo.astron.nl/). The [TESS manifest](../../phase/archive.csv) identifies sectors 19 and 60. The optical windows span ±4 hours of ASTRON dates, with a second convention covering the next eight hours. Both aperture and corrected flux must exceed the local hour median by 1% and five robust scatter scales. All local noise estimates use 1.4826 times the median absolute deviation.
