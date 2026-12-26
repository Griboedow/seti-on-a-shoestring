# LHS 1817 in individual TESS pixels

A template from flare light predicted some of the image changes at the orbital period. Inside the aperture it reduced squared error by **15–67% on all five visits**, after we removed total light and both position terms. Four of the five forecasts were worse outside. The pattern could reflect wavelength dependence of the camera. One pattern cannot explain all the observations.

![Predicted and measured orbital images after removing the total light and centroid](shape.png)

## What was left to predict?

We already knew the total light in the aperture and the [positions of its different components](../quadrature/findings.md). A TESS aperture containing eight pixels still has five independent shape measurements after removing those three numbers. We used the [original detector images](archive.csv) to test whether color-dependent sensitivity, blending or another common image pattern could explain more than a position shift.

Let F be excess flare light, D the second cosine of the orbital wave and P the fundamental at maximum brightness. Divide each image by its own total inside the pipeline aperture. H is the fundamental a quarter cycle later, divided by the same amplitude as P. Its sum inside the aperture is zero. If all normalized images differ along a single pattern, two predictions follow.

~~~text
P − D = a (F − D)
    H = b (F − D)
~~~

We took a and b from the corresponding signed centroid differences divided by the flare displacement. The coefficients were fixed before retrieving the images. We used the [same two-day regression](../quadrature/measure.py), excluding an hour around each [event](../flares/findings.md). Within each sector we measured D in alternating blocks to predict the other blocks, then reversed the roles. This avoids shared subtraction noise. We pooled F over the disjoint flare samples.

## How well did it work?

The table shows percentage reduction in squared error relative to predicting zero, summed over both splits. We removed the total light and both position terms before scoring inside the aperture. We also [tested](scores.csv) exterior pixels after removing a tilted sky. Negative values mean a larger error.

| Sector | P − D inside | H inside | P − D outside | H outside |
|---|---:|---:|---:|---:|
| 19 | +50% | +44% | −42% | +7% |
| 20 | +15% | +11% | −3% | −1% |
| 59 | +52% | +56% | −23% | +9% |
| 60 | +67% | +8% | −4% | −1% |
| 73 | +60% | −24% | +5% | +0.4% |

The [primary test](plan.md) required lower error for P − D inside every available aperture across at least three visits. It passed, despite one half of sector 20 showing a loss. Summed over the five sectors, squared error fell 56% inside and rose 14% outside. H was less predictable. Its combined interior error rose 11%, largely due to sector 73.

In 4,096 resamples of two-day blocks per sector we centered the fluctuations and added either zero or the predicted signal. In every sector P − D reduced the internal error in all 4,096 signal trials and at most one zero trial. Simulated exterior sensitivity was 82–100%. These rates condition on F and on the centroid coefficients. A noisy flare image, color-dependent aperture losses, background leakage or pointing errors could mimic disagreement.

## How stable is the result?

* The [aperture check](checks.csv) reproduces the sums in 69,603 images within 0.13 parts per million of the median flux and the raw centroids within 0.000001 pixel. The flare displacement without pointing correction differed by up to 0.092 pixel from the earlier estimate. We [estimated](pointing_plan.md) the response of each pixel to the two pipeline pointing coordinates away from the events and subtracted that effect in the flare images. All five internal P − D scores stayed positive. Three exterior scores remained negative.
* [Removing any one flare](pointing.csv) retained positive internal P − D scores in the four sectors with multiple complete events. Only one event contributed to sector 73. Halving the event exclusion to 30 minutes also retained five positive scores. We corrected an initial error in the flare baseline gap from 0.1 to five minutes before the event. The previous internal scores differ by less than one percentage point.
* An [additional prediction](orbit_plan.md) replaces the flare template with the in-phase image itself. With a single achromatic variable neighbor and a steady double-wave reference, H = (b/a)(P − D) as entire images. Predicting either group from the other gave −1% and +47% inside the first two sectors, 19 and 59. In [reserved sectors](linked.csv) 20, 60 and 73, only sector 20 improved (+22%, −13%, −17%). Both losses can change sign under deletion of one block. The test failed its requirement of three improvements.

The images and the earlier centroids use the same photons. These comparisons cannot establish the surface temperature or assign an origin to the variability.

## Reproduce

After [extracting the light curves](../flares/findings.md#how-to-check), run the following in this directory with the [repository requirements](../../requirements.txt).

~~~sh
python fetch.py
python image.py
python pointing.py
python verify.py
python figure.py
~~~

The last two commands work offline from the [stored images](shapes.csv) and result tables. The verification recomputes the projected image scores. The download checks each original checksum over its entire FITS extension when present, as well as a digest of the complete file.
