# The water maser peaks do not behave like a frequency-inverted copy

**None of 19 later measurements of WX Serpentis matched both the predicted velocity and the predicted flux.** Even allowing a fit to those same 19 observations, velocity alone can match every date while the joint fit reaches at most seven.

![Later measurements all miss the target box. Retrospective velocity matches are common but matching the same peak flux is much harder.](copy.png)

## What transferred?

A frequency inverter would produce a second spectral line that moves in the opposite direction when the input frequency changes. The [prediction](plan.md) allowed the inverter's reference frequency to drift at a constant rate. Among eight blue–red combinations in the 22 GHz water line, only B2 and R1 had at least 12 paired measurements in each half.

On 18 early dates the fitted velocity sum was 8.545 + 0.0433t km/s, with t in years from 5 June 2009. The predicted red flux was 1.405 times the blue peak. On the [19 later dates](predictions.csv), nine passed the velocity tolerance and three passed the flux tolerance. These were **different dates**. At the September 2019 flare, the predicted red peak was 170 Jy and the measured peak was 5.6 Jy. On five further late dates with B2 but no R1, all forecasts exceeded five times the reported RMS. The table does not give upper limits for blended components.

The [mean absolute velocity error](result.csv) was 0.492 km/s, below 0.768 for a frequency translation but above 0.178 for a straight trend in R1 alone. Mean absolute log flux error was 1.51 against 1.07 for a sinusoid at the optical period. Exchanging detrended red residuals in local pairs gave equal or smaller joint errors **384/512** times. These ranks assume local exchangeability. Accelerating clumps and variable stellar pumping can break that assumption.

## Could the component labels hide a match?

After the failed forecast we [allowed arbitrary reassignment](coverage.md) on the later dates. We even selected the gain and drift to maximize the number of matches there. The table gives exact [upper bounds](coverage.csv) using the reported peaks. The same blue–red pair must meet both tolerances on a given date.

| Permitted peaks | Later dates | Velocity only | Flux only | Both |
|---|---:|---:|---:|---:|
| B2 and R1 | 19 | 19 | 7 | 7 |
| B2 and either red | 24 | 19 | 9 | 8 |
| Any blue and either red | 24 | 20 | 11 | 8 |

Widening the velocity tolerance to 0.5 km/s for rounding raised the most permissive joint maximum to 9/24. No assignment came close to the 75% rule. These bounds concern the listed peaks with one gain. They do not constrain weak additional lines, changing gain or a relay seeing a different beam.

## Recovery

In [2,048 trials per case](recovery.csv) with synthetic R1 values, the full rule succeeded every time at independent 0.05 km/s velocity and 0.10 log flux scatter. Recoveries fell to 1,050 at (0.20, 0.25) and one at (0.40, 0.50). A control copying flux while **translating** frequency passed the permutation cut alone in 2,013 trials. None passed the full rule. Neither did inverted velocities with unrelated fluxes or either red-only simulation. The trials condition on detections and preserve the original blue peaks. They do not simulate spectral extraction.

## Reproduce

The [reduced table](water.csv) contains velocities in km/s and peak fluxes and RMS in Jy from [Lim et al., table 4](https://doi.org/10.3847/1538-4365/ad7d80), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use the repository environment and run these commands here.

```sh
python reduce.py
python search.py
python coverage.py
python verify.py
python figure.py
```

[Verification](verify.py) parses the source separately, refits all 37 paired dates, enumerates all swaps directly and checks the maxima by intersecting intervals of slopes at fixed velocity anchors. The search, bounds and plot run offline on the reduced table.
