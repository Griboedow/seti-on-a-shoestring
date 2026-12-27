# C48 needs four well-spaced velocity measurements

The [129.77-day prediction](../../companions/findings.md) cut squared error on 30 Gaia visits by 50.61%. **49.02 percentage points of that gain can also be represented by a flexible function of scan angle.** The same procedure nearly erased the forecast for a known binary, Gaia BH1. This test cannot distinguish an orbit from an instrumental pattern.

A useful independent check is possible without knowing the orbital phase. Obtain velocities around days **0, 32, 64 and 96**, with precision near **1 km/s**. Under the circular orbit assumptions below, even an unfavorable phase gives a true range of at least 6.76 km/s with two days of scheduling flexibility. This is a forecast. We have no new spectra.

![Prediction power left after modeling scan angle, and minimum velocity range versus timing flexibility](comparison.png)

## How much of the prediction is distinct?

For Gaia DR4 source 2095551965773599360 we reproduced all 30 [original predictions](../../companions/c48_validation.csv) made from 64 training visits. We kept the orbit fixed. In the validation sample we removed from both data and prediction any pattern representable by the original position, proper motion, parallax and third scan harmonic plus additional harmonics of scan angle. This uses the same validation measurements retrospectively.

The [plan](plan.md) specified order seven as primary, with orders five and nine for comparison. Power is the fraction of the squared prediction left after that projection. The two gains refer to the same original squared error and sum to 50.61 percentage points before rounding. A negative gain means the remaining prediction made the fit worse.

| Highest order | Residual dimensions | Power left | Gain shared with angle | Gain left |
|---|---:|---:|---:|---:|
| Original | 23 | 100% | 0.00 | +50.61 |
| 5 | 17 | 30.21% | +52.18 | −1.57 |
| 7 | 13 | 1.94% | +49.02 | +1.59 |
| 9 | 9 | 0.14% | +50.74 | −0.14 |

At order seven the remaining prediction had fitted scale 1.24, reduced the **remaining** squared error by 5.76% and helped in [17 of 18 group deletions](omissions.csv). But the sign changed at the other orders and the retained power missed the planned 20% minimum. The [earlier whole-sample check](../../companions/aliases.py) used different nuisance terms and more visits. Its 61% loss of power answers a different question.

[Gaia BH1](https://arxiv.org/abs/2209.06833) retained just 0.00188% of the power of its circular prediction at order seven, with five residual dimensions. C23 retained 0.30%. This severe loss can happen for a real binary. The [full table](gain.csv) repeats the order-seven deletion count and joint decision for each order.

In [2,048 trials per strength](power.csv) with groupwise sign changes in the residuals, the order-seven gain was positive in 390 trials with no injected orbit and 1,652 at full strength. **Zero trials could pass the full rule**, since the projected power fraction is fixed by the sampling. These trials cannot reject a companion. The [original spectra](../../companions/rvs_sensitivity.csv) also had low sensitivity.

## A phase-independent velocity test

Assume a circular primary velocity with period 128–131 days and semiamplitude K ≥ 5.7 km/s. These are rounded scenarios informed by the [conditional fits](../../companions/c48_interval.csv). They do not form a joint confidence region. Use the same instrument and a consistent barycentric velocity scale.

For four observations every 32 days, each with timing error at most δ days, the largest phase gap including the wrap is bounded by

**g = max((32 + 2δ)/128, 1 − (96 − 2δ)/131).**

Some visit falls within g/2 cycles of each velocity extremum. Therefore the true sampled span is at least 2K cos(πg), for either sign of the orbit. With two visits there is always a phase placing the two measurements symmetrically around an extremum, giving identical velocities.

| Timing allowance | Minimum span bound | Smallest sampled grid span | Power bound at 1 km/s | At 2 km/s |
|---|---:|---:|---:|---:|
| Exact | 7.61 km/s | 7.91 km/s | 98.7% | 32.6% |
| ±2 days | 6.77 km/s | 7.09 km/s | 95.0% | 22.6% |
| ±5 days | 5.38 km/s | 5.74 km/s | 74.6% | 10.7% |

The [values](velocity.csv) are rounded. The grid checks endpoint schedules, 31 periods and 3,600 phases. The analytic bound also covers intervening times. For independent Gaussian errors of 1 km/s per visit, a measured span above 4.4463 km/s rejects constant velocity at a family error rate of at most 1% across six pairs. For 2 km/s the threshold doubles. The power bound uses the chance that just the true extreme pair crosses this threshold in the correct direction.

A flat sequence would challenge this specific circular model. Detecting a change alone would still leave its period, cause and association with the infrared flux open. Eccentricity, a smaller amplitude, spectral blending or stellar variability can defeat the [design](velocity_plan.md).

## Replay

From this directory use the [project environment](../../requirements.txt) and run `python decompose.py`, `python velocity.py` and `python plot.py` offline. To rebuild [the validation data](visits.csv), install `pyarrow==27.0.0` as well and run `python extract.py` first. The extraction checks the [original digests](../../companions/epoch_inputs.csv) and uses public ESA Gaia and DPAC data.

[Five follow-ups](../README.md) · [Earlier companion search](../../companions/findings.md)
