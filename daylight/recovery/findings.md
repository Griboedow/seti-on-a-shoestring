# TESS can recover a six-day dip with references five days away

**The original comparison missed all 92 simulated two-day losses. Moving both reference intervals to 60–70 hours away recovered 49.** For six-day losses, the timing of the test mattered. At the end of ingress the same comparison recovered none. Using references 120–130 hours away recovered 45 of 92 across 14 stars.

These are injections into TESS images of known variables. They test how to check a predicted dimming at a fixed time. They provide no evidence that these stars underwent actual multi-day eclipses.

![Six-day trapezoid with overlapping comparison windows. References 120–130 hours away stay outside the dip and recover 45 of 92 at each tested duration.](recovery.png)

The shaded pairs mark the ten-hour reference intervals. We required the central image to be fainter than **both** references. In the example, the later orange interval falls completely inside the deepest part of the dimming. The earlier orange interval still shows normal light. Comparing against the dimmer side removes the signal.

## What the extra reach costs

We used the [same 92 shifted times](../../isolated/baseline/equal.csv) on all 16 stars, excluding the original Gaia observations as test centers. Some predicted times have too few clean images on one side. We counted them as failures in every comparison below.

| Distance on each side | Usable times | Sector edge | Internal gap | Hits without injection |
|---|---:|---:|---:|---:|
| 10–20 h | 92 | 0 | 0 | 0/92 |
| 60–70 h | 66 | 14 | 12 | 0/66 |
| 120–130 h | 55 | 31 | 6 | 0/55 |

An edge means that fewer than eight nominal half-hour slots fit on one side within the movie's time span. Two edge failures also had an internal gap on the opposite side. Quality and pixel masks cost individual exposures but no additional windows. The unmodified controls passed the [planned false-hit check](plan.md) for all methods. Repeated times share stars and images, so these zeros cannot establish a survey false-alarm rate.

## Full-depth recovery

Each entry gives new detections out of **92**, first testing at the event midpoint and then at the end of ingress. In the second test the midpoint comes a quarter-duration after the prediction. The central timestamp and the two reference intervals stay fixed.

| Full duration | 10–20 h | 60–70 h | 120–130 h |
|---|---:|---:|---:|
| 2 days | 0, 0 | 49, 49 | 45, 45 |
| 3 days | 0, 0 | 49, 49 | 45, 45 |
| 4 days | 0, 0 | 49, 38 | 45, 45 |
| 5 days | 0, 0 | 49, 9 | 45, 45 |
| 6 days | 0, 0 | 35, 0 | 45, 45 |

At two days the 60–70 h method met the half-sample prediction. Its 49 recoveries spanned 15 stars. At six days the 120–130 h method cleared the one-third target for both placements. The same 45 timestamps passed across the grid with the farthest pair. Both references remained outside every injected event, and each central frame retained at least 98% of peak simulated depth.

**Only 43 times on 14 stars supported all three methods.** At those same times the two-day comparison gave 0, 32 and 36 detections at both placements. The apparent advantage of 60–70 h over 120–130 h in the full sample comes from better coverage. At six days the totals on common coverage were 0, 26 and 36 at midpoint, then 0, 0 and 36 at the end of ingress.

At one quarter of the simulated depth the farthest pair recovered only 15 of 92 across five stars. The 60–70 h method gave 17 for two days, falling to ten at the six-day midpoint and zero at the end of ingress. The closest pair still gave zero. [All counts](counts.csv) include distinct stars and common coverage.

## Method and limits

[Hippke et al. 2019, §4.6](https://arxiv.org/abs/1906.00966) showed how transit recovery depends on the detrending window. We [fixed this reanalysis](plan.md) after the [48-hour failure](../../isolated/baseline/findings.md). We compared three separations with the same interval length, quality mask and [image test](../../isolated/baseline/plan.md). We used all qualifying samples in each interval. Actual frame counts differ with coverage.

We inserted one trapezoid at a time into all contributing images, including the references. Each ramp lasts a quarter of the duration. We integrated the loss over each 30-minute exposure. The peak comes from the observed Gaia G loss (10–50%), a color-based TESS rate and a Gaussian image of width 0.9 pixel. The test re-estimates the reference and both sky models. It keeps existing errors, flags, blends and stellar variability. The simple image model omits changes in pointing and photon noise caused by a real event. A central detection alone cannot establish the shape, duration or origin of an actual dip.

## Reproduce

From the repository root with the [existing environment](../../isolated/requirements.txt) run

```sh
export OPENBLAS_NUM_THREADS=1
python daylight/recovery/verify.py --all-pixels
python daylight/recovery/simulate.py
python daylight/recovery/summarize.py
python daylight/recovery/plot.py
```

[MAST TESScut](https://mast.stsci.edu/tesscut/) supplied [16 sector movies](../../isolated/baseline/files.csv) with 19,047 frames. Of the [6,648 required frames](movies.csv), 4,530 were already saved in the [original cubes](../../isolated/baseline/findings.md). The [north](north.npz) and [south](south.npz) archives add 2,118 frames plus full timestamps and quality masks. To repack from the original cached ZIPs use `pack.py`. With those ZIPs add `--zips` to the verifier.

The [independent verifier](verify.py) reconstructs the [windows](coverage.csv), integrates the ramps by pieces, checks the [5,796 trials](trials.csv.gz) and reproduces the previous unmodified and 48-hour scores. It refits a subset by default. We also checked all 4,473 usable fits from the raw archives using independent normal equations.

[Project](../../README.md) · [Earlier experiment](../../isolated/baseline/findings.md)
