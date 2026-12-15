# Does a three-cadence window cover the predicted trip?

**Usually under a circular clock with well measured transit times. Often it can fail under modest deviations from circular motion.** For 30,223 early opportunities with nearby transit timings for both planets, smoothing those timings puts at least one pulse outside the window in an estimated **4.53%** of trips. Timing noise by itself gives **3.42%** in an illustrative calculation. The difference cannot be read as a physical loss rate.

This is a sensitivity audit of the [frozen passage protocol](../passage/protocol.md). We used all 1,578 directions in the [schedule](../passage/schedules.csv). We did not open any Kepler light curves, read the photometric rankings or change the search sample. A missed pair here means two instantaneous pulses fell at the modeled orbital events and at least one was outside its three adjacent integrations. Gaps, masks, detector dead time, pulse energy and the statistical threshold can cause additional losses.

![Timing errors in two example systems and the fraction of missed pairs in separate scenarios](timing.png)

The green band in panel A guarantees capture of the departure pulse on a gapless grid. Its vertical scale becomes logarithmic outside ±60 minutes. Panel B separates timing tests on the measured subset from geometry tests on all nominal early trips. Equal weighting of directions gives rare, long-period schedules more influence.

## What the actual timings say

We reconstructed transit times from [Holczer et al. (2016), Table 3](https://doi.org/10.3847/0067-0049/225/1/9) and compared them with the exact catalog clocks used for the search. Of 151,218 nominal Q0–8 opportunities, only **20.0%** had acceptable timing measurements bracketing both endpoints. These cover 867 directions at 245 of 357 stars. No measured loss fraction below should be extrapolated to all 1,578 directions.

| Diagnostic on the same supported trips | Equal trips | Equal directions |
|---|---:|---:|
| Direct interpolation of adjacent transit measurements | 13.97% | 26.02% |
| Measurement noise alone for direct interpolation | 15.22% | 25.82% |
| Local fit to eight transit times per planet | **4.53%** | **12.64%** |
| Measurement noise alone for local fits | 3.42% | 9.01% |
| Local fits with the measured slopes also changing flight duration | 4.56% | 12.67% |

A late transit can reflect a genuine orbital delay or an uncertain measurement. Smoothing attenuates noise and can hide rapid changes. The [median larger endpoint shift](scale.csv) under smoothing was 6.52 minutes, the 95th percentile 36.41 minutes. The median propagated uncertainty was 9.46 minutes. When we withheld individual transit times from their local fits, 4.54% of 22,304 [omitted measurements](held_out.csv) differed by over twice their combined assigned errors.

As a stricter check, we split the eight epochs into two alternating sets. Both fits put at least one pulse more than two cadences out in the same direction on **368 trips**. Independent Gaussian timing errors would give about 125 in this model. Successive trips reuse measurements. Neither count is a count of independent events or a calibrated lower bound. Among 319 directions with strong timing coverage, the corresponding fractions were 0.75% and 0.073%.

## Why two clocks matter

For periods P and Q and a fixed duration, the common shift is `A × departure delay + B × destination delay`, with `A = Q/(Q−P)` and `B = −P/(Q−P)`. Equal delays pass through once. Opposite delays can be amplified by `(P+Q)/|Q−P|`. In the supported subset the smoothed miss fraction rises from 0.88% at amplification up to 2 to 27.3% at 4–8. The latter also has a 17.2% noise-only fraction.

These [examples](examples.csv) use the first supported opportunity in each direction. All shifts are in minutes, including the small light-time correction at each end.

| Direction | Departure BKJD | Two fitted transit delays | A and B | Departure and arrival shifts |
|---|---:|---:|---:|---:|
| Kepler-210 b → c | 138.0196 | −0.65, +2.22 | +1.444, −0.444 | −1.62, −2.24 |
| Kepler-9 b → c | 146.2501 | +330.63, −104.14 | +1.981, −0.981 | +756.90, +759.19 |
| Kepler-11 b → c | 186.4430 | −9.72, −1.12 | +4.787, −3.787 | −41.61, −42.55 |

Kepler-9 has [known dynamical timing variations](https://doi.org/10.1126/science.1195778). Both alternating estimates give a shift over 11 hours in its first example. Kepler-11 illustrates uncertainty amplification. Its two alternating departure estimates are −125 and +96 minutes, so the apparent 42-minute displacement is poorly determined. The largest amplification of 53.2 belongs to Kepler-132 b/c. [Lissauer et al.](https://doi.org/10.1088/0004-637X/784/1/44) argue those two planets orbit different stars in a binary. A shared KIC need not identify a physical transfer pair.

## Which schedules are most predictable?

The [timing-only screen](design.md) identifies **87 directions at 40 stars**. The [full list](precise.csv) includes both directions between Kepler-210 b/c, Kepler-25 b/c and Kepler-18 c/d. None of their 6,173 supported trips across all 87 directions was missed by the smoothed circular calculation. This subset was chosen for timing precision using the same measurements. It is not a blind prediction of late transit deviations or a replacement for the original testing family.

Light travel contributes at most 3.14 minutes to either early endpoint and changes the smoothed miss fraction by just 0.0015 percentage points. Period and epoch uncertainties are more sensitive to covariance. For all nominal Q9–17 trips the formal catalog error model gives 2.27% missed if the errors are independent and 0.32% with a within-planet correlation of −0.9. These are illustrative scenarios. No Q9–17 transit residuals enter the calculation.

## The stronger assumption is circular motion

For a separate stress test we gave both planets the same small eccentricity and evaluated 64 combinations of fixed periapse directions. We solved the times to antipodal positions using Kepler's equation. Varying the travel time uses an ellipse with its two apsides at the instantaneous planetary radii. Keeping it fixed isolates just the angular effect. These are sensitivity scenarios for unknown orbits, with no measured eccentricities assigned to the stars. [Kepler multi-planet eccentricity measurements](https://arxiv.org/abs/1505.02814) give good reason to examine departures of this size.

| Early scenario | Equal trips | Equal directions |
|---|---:|---:|
| e = 0.001 with varying travel time | 1.13% | 7.19% |
| e = 0.01 with fixed travel time | 26.73% | 57.89% |
| e = 0.01 with varying travel time | **57.64%** | **78.53%** |
| e = 0.01 with varying travel time and aligned periapses | 51.61% | 75.84% |

At e = 0.01 the two Kepler-132 b/c directions fail a conservative uniqueness check, leaving 151,210 opportunities. Even among the 87 precise clocks, the varying-duration e = 0.01 scenario misses 71.9% of nominal early trips. The most tolerant examples in that subset are Kepler-732 b/c in either direction, at about 20% missed.

A null photometric result would constrain unusually bright recurrent events that follow the specified circular timetable. A broader test would need independent orbital solutions and a prospective rule for uncertain phases and travel times. Increasing the window to accommodate all geometries would also collect more unrelated light.

See [calculation and reproduction](methods.md), [all directions](directions.csv), [summary by sample and weighting](summary.csv) and [numerical checks](checks.json).
