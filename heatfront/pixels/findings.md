# LHS 1817 in individual TESS pixels

**Interim check.** The pattern of flare light predicted some aspects of the orbital image inside the aperture on both available visits. The main prediction made the residual larger outside. The archive returned service errors for sectors 20, 60 and 73. Two sectors are too few to meet the [three-visit requirement](plan.md).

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
| 59 | +52% | +56% | −22% | +9% |

* In 4,096 resamples of two-day blocks per sector we centered the fluctuations and added either zero or the predicted signal. In both sectors the predicted P − D improved the internal error in over 99% of trials under the signal model and less than 1% under the zero model. The exterior test also had high simulated sensitivity. These rates condition on F and on the centroid coefficients. A noisy flare image, color-dependent aperture losses, background leakage or pointing errors could mimic disagreement.
* The [aperture check](checks.csv) reproduces the archived sums within 0.12 parts per million of the median flux and the raw centroids within 0.000001 pixel. The fitted pixel centroids can differ from corrected estimates because the pipeline pointing correction moves the coordinates. We fit pointing terms to each pixel. This does not deconvolve the optics.
* An [additional prediction](orbit_plan.md) uses the in-phase image itself in place of flare light. If a single achromatic neighbor varies alongside a source of the second harmonic, H = (b/a)(P − D) as entire images. We predict one group of blocks from the other. The [first two sectors](linked.csv) give −1% and +47% inside. Neither improves outside. This test awaits at least two more sectors.

The images and the earlier centroids use the same photons. These comparisons cannot establish the surface temperature or assign an origin to the variability.

## Reproduce

After [extracting the light curves](../flares/findings.md#how-to-check), run the following in this directory with the [repository requirements](../../requirements.txt).

~~~sh
python fetch.py
python image.py
python verify.py
python figure.py
~~~

The last two commands work offline from the [stored images](shapes.csv) and result tables. The verification recomputes the projected image scores. The download checks each original checksum over its entire FITS extension when present, as well as a digest of the complete file.
