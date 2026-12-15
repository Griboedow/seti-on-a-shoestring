# How a fading star can look like a timed flash

**The apparent Kepler-27 excess is concentrated near the stellar image. The timing disagrees with a beam switching on.** In quarter 10, the star was already brighter before the predicted crossing and continued to fade during it. A moving median applied after removing transits made the slope look like a positive excursion. A different estimate of the same sloping baseline reduced the later four-time image contrast from **+646 to +21 parts per million**. The signal already failed the original exposure and early-repeat criteria.

![Kepler-27 during the two strongest windows. Measured flux on the left, the apparent signal before and after allowing for the slope on the right.](windows.png)

The green bands show the two predicted crossings. The blue dots combine one-minute measurements into 20-minute bins. The pale line connects the original long samples. Open points were masked from the search. Each series on the left is centered on its own mean in the window. The plots on the right use the same positions and image model for both curves. A moving median gives the red points. A moving straight line gives the green points.

## Why look at this star?

We [specified a four-system test](https://github.com/Griboedow/seti-on-a-shoestring/blob/c8a997f/nodes/forecast.md) using published orbital state vectors. The predicted line of sight from Kepler-27 d past planet c had only **10 usable early episodes and 11 later ones**. We required at least 12 in each period. Its early score was negative. The later four-time contrast nevertheless beat all 9,999 rotations of the schedule. The four-time statistic includes three displaced control terms. Two direct windows, in quarters 10 and 15, supplied much of the apparent brightening at the actual crossing times.

We saw these long-cadence results before [specifying the image and timing checks](https://github.com/Griboedow/seti-on-a-shoestring/blob/91e7360/aperture/protocol.md). The short samples and pixels share the photons of the original observations. They can identify what produced an excursion. They provide no independent detection.

## Did the light turn on at the calculated time?

We integrated the published planetary system to locate entry into and exit from the 2° cone. We then compared the mean inside each crossing with the means in equal-duration windows immediately before and after. The [six monthly files](manifest.csv) provide a second time sampling. The [two measured windows](boundaries.csv) give the following flux changes, in parts per million of the monthly median.

| Quarter | Duration | Usable minutes before / inside / after | Inside minus before | Inside minus after | Inside minus mean of both sides |
|---|---:|---:|---:|---:|---:|
| 10 | 210 min | 149 / 192 / 181 | −1,543 | +963 | −290 |
| 15 | 213 min | 147 / 215 / 213 | +45 | +590 | +318 |

The smaller of the two differences tests whether both edges are present. Among translated windows in the same month, 96.6% and 11.9% respectively did at least as well. Neighbouring shifts overlap. These are descriptive ranks. Comparing just one hour on either side of the predicted entry gives −1,691 and +399 ppm. There is no common, sharply timed rise.

We added artificial light over the exact predicted intervals. At 500 ppm the corresponding two-edge ranks were 0.813 and 0.0061. At 1,500 ppm they were 0.0847 and 0.000034. In Q10 the underlying slope is strong enough to obscure even a substantial added pulse.

## The spatial test

![Median image, independent transit decrements, original residual and the estimated pointing contribution in Q10 and Q15](shapes.png)

The aperture sums from the pixels reproduce the public SAP measurements to within **0.14 ppm** of the quarterly median over [55,484 usable long cadences](pixel_checks.csv). We learned the image response to changes in telescope pointing outside the direct and displaced windows. We fitted each difference image with the median stellar image, a uniform change in sky level and the two pointing responses. We verified the spatial template using the [light lost in 106 measured transits](transits.csv) of planets b and c. The cosine similarity of those quarterly images to the median stellar image ranges from 0.90 to 0.98.

| Direct window | Aperture | Fitted star | Pointing within aperture | Sky within aperture | Image similarity | Local upper rank for star |
|---|---:|---:|---:|---:|---:|---:|
| Q10 | +899 | +782 | +3 | +34 | 0.854 | 0.0304 |
| Q15 | +655 | +810 | −115 | −66 | 0.723 | 0.0145 |

Flux contributions are in ppm. The fit allows residuals. The [pixel measurements](images.csv) are consistent with a component near the star, particularly in Q10. A change in the star's own light will also look like the star. Neither the location of an individual planet nor its role in the variation can be inferred from these images.

## A check prompted by the slopes

The survey estimates a local baseline in 49 samples, omitting measurements near transits and marked exposures. Shortly after such a gap, most of the surviving points can lie **later** than the time being measured. On a falling light curve those later points are fainter. Subtracting their median gives an artificial positive residual with the shape of the star.

We tried a [straight-line fit](ramp.py) in exactly the same window and with the same mask after seeing the results. For a pure linear trend, multiplying minus its slope by the median time displacement predicts the median-filter bias. In the two highlighted crossings this calculation predicted **+876 and +612 ppm**. The [measured fits](trend_checks.csv) are as follows.

| Direct window | Original median | Local line | Local line excluding the crossing |
|---|---:|---:|---:|
| Q10 | +782 | −202 | −295 |
| Q15 | +810 | +143 | +163 |

The linear filter attenuates real signals too. Its [response](line_response.csv) to artificial stellar signals was 61–62% for these two windows. The [original median](injections.csv) recovered 70–94%. The change is too large to interpret safely as a brief source turning on. The physical cause of the slower brightness change is open.

Across all 11 later episodes the stellar estimate at the direct times goes from +328 to +115 ppm. The four-time contrast falls from +646 to +21 ppm. The estimated contribution of the linear slope to that latter contrast is +520 ppm. Omitting both leading windows from the original median calculation leaves a direct mean of +118 ppm and a four-time contrast of +584 ppm. The [displaced control measurements](omit.csv) matter substantially. These summary values use visibility weight divided by the quarterly relative flux noise. They are image diagnostics in ppm and cannot be equated to the clipped, standardized score of the survey.

## Reproduction

The [Kepler archive manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf) describes the target pixel files. We sum the calibrated FLUX values selected by aperture bit 2 and align the observations by cadence number. In [4,949 complete long samples](cadence_check.csv) the short and long measurements correlate above 0.9997 in all six months. Small shifts in zero point remain. For comparison with the surrounding light curve we use the short data's own median.

Run in this directory after preparing the two Kepler-27 light curve halves in [the main survey](../relay/quarters.py). The time series of [fixed coefficients](../nodes/test/k27_coefficients.csv) is included. The [file list](manifest.csv) records 17 long and six short files totalling 89.3 MB. The figures can be made from the public tables alone.

~~~sh
python get.py
python pixels.py
python minutes.py
python ramp.py
python figure.py
python verify.py
~~~
