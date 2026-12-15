# Can a weak transmitter wait for a predictable moment?

**A small gain from waiting disappeared against a linear receiver.** In 241 TESS stars with three usable visits, the local predictor needed a median 1.14% less attenuation at selected times than across all times in the two later visits. On those exact slots the linear receiver did better in 434 of 482 comparisons. No source met the 20% repeated improvement criterion. No recurring excess of dimmings appeared.

![TESS comparison of required attenuation and acquisition of simulated bits after adding noise](slots.png)

## What would create the incentive?

Suppose a shutter can make only a small fractional change to an already bright, variable source. A receiver must separate a deliberate dip from natural variability without an exact replica. If the uncertainty of the next reading changes predictably, both sides could use the recent light curve to choose low-risk times. They must agree on the measurement grid, training data and past signal. This question separates the benefit of *when to send* from the benefit of a [nonlinear receiver at known times](../reference_prediction/README.md).

The [protocol](protocol.md) reuses the three two-minute TESS visits for each of 138 flare-selected stars and 182 nearby planet hosts. The calibration and predictions were [locked](lock.json) on [A](A.csv) before applying this new test to [B](B.csv) and [C](C.csv). These are previously studied observations. No assumption of chaotic stellar dynamics enters the trigger.

| Stage | Valid predictions | Selected times | Both schedulers have coverage | At least 64 complete dip trials |
|---|---:|---:|---:|---:|
| A, last quarter | 1,011,469 | 73,017 | 279 | 280 |
| B | 4,524,372 | 317,463 | 255 | 276 |
| C | 4,362,918 | 307,861 | 260 | 278 |

Forty targets lacked a usable A model. Six later visits were unusable with frozen models. Across all three visits **103 flare-selected stars and 138 planet hosts** had adequate trigger rate and counts. We compared the attenuation needed to reach 10% raw error using a midpoint decision in log flux, assuming known slots and equiprobable symbols. Relative to the best of two receivers at uniformly sampled or pooled times, selected slots cost a median **5.01% more** attenuation in the later visits of those 241 targets. The largest improvement retained in the worst of all three visits was 6.67% on TIC 38586438. Improvements here are fractional changes in required depth.

## Did the selected times contain dips?

Among 697,057 complete trials, 1,567 failed the background check. We counted 739 downward events with recovery in both flux reductions and 999 sign-reversed events. No modeled visit passed. The largest downward excess was 1.35 percentage points, below the required 15. The reductions share photons, and events from a single star can cluster.

The [separate injection test](challenge.md) required at least 64 complete trials per visit, independent of the scheduling comparison. **276 stars** qualified. With perfectly known times the [three-visit test](dimming_sensitivity.csv) recovered simulated balanced data on 139, 190, 267 and 275 stars at depths of 0.5%, 1%, 3% and 10%. An ordinary alternating 3% dimming also passed on 266 stars. Constant 3% dimming at every slot passed on 18. This checks for a restricted incidence of dips. The test cannot distinguish an external message from a timer.

## Can independent receivers find those times?

We replayed both later visits of [32 targets](reacquisition.csv), placing 70,409 simulated binary symbols at 3% depth. Nine clean exposures separate any two possible transmissions. At zero extra noise the receiver reacquired every slot despite modulation, with 887 bit errors. Small differences in observed flux changed the neighbors used to predict uncertainty. Missing one early trigger can displace several later decisions.

| Extra receiver noise in units of A residual scatter | Matched slots / sent | Matched / receiver triggers | Correct at matched slots / sent |
|---:|---:|---:|---:|
| 0 | 100% | 100% | 98.74% |
| 0.05 | 49.34% | 52.12% | 48.75% |
| 0.25 | 20.86% | 23.01% | 20.57% |
| 1 | 7.49% | 10.54% | 7.27% |

These [counts](noise.csv) use the true positions to assess matching after reception. Extra triggers can insert spurious bits. Correct matches therefore overstate the reliability of a sequential message. Even the sender saw the original measurement noise. Both parties shared a training library, missing samples and a processed TESS light curve. Differences in viewing geometry, integration and clock recovery are outside this model.

## Replay

Run `python verify.py` here with the [repository environment](../../requirements.txt). It checks the input locks, visit identities, all decisions and sensitivity summaries. A [compact example](example.npz) contains the masked log fluxes and background for TIC 2761472 sector 29. The check retrains on this example and replays its attenuations end to end.

For a full replay first acquire the [active sample](../return_visits/README.md) and [planet hosts](../grammar_visits/README.md) by running `python fetch.py A B` and `python fetch.py C` in **each** source folder. In this directory run `python survey.py A B C`, `python challenge.py`, `python verify.py --cache` and `python figure.py`. Use one BLAS thread per worker for the archived fit. The survey and challenge check regenerated tables against the saved ones. The cache option also compares the compact example with its upstream reduction.
