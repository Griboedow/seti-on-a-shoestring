# A frame keeps the next bit in place

**Putting one bit into each known frame contained the effect of timing mistakes. The best overall TESS result came from a fixed clock.** This is a receiver simulation on previously observed light. It does not report any naturally encoded bits.

In an [earlier replay](../state_slots/README.md) a change in the predicted uncertainty shifted later sampling times. Here we pay for a shared frame clock and use one bit per 20 exposures. The sender chooses exposure 10 if the recent light predicts a low risk, otherwise it waits for exposure 20. Both positions follow nine clean readings. A timing mistake in one frame cannot move the next frame.

The [frozen test](protocol.md) compares a receiver that independently estimates the chosen position with a reader that checks both, deciding one when either residual is sufficiently negative. Each trial scores both possible transmitted bits in the same noise realization, giving equal weight to zeros and ones. The fixed sender always uses the first position and consumes the same number of frames. A simple alternative waits when the past slopes have high total squared amplitude.

## Tests on 32 stars

In two later TESS visits, all 32 stars supplied at least 440 complete frames per visit. The table pools 48,808 frames. We added independent receiver noise at 5% of the earlier calibration scatter. These are bit errors with the local predictor.

| Timing and reader | Times matched | Error at 3% depth | Error at calibrated depth |
|---|---:|---:|---:|
| Fixed first position | 100% | 1.39% | 10.16% |
| Predicted risk, direct | 86.23% | 8.03% | 15.67% |
| Predicted risk, check both | Irrelevant | 1.90% | 14.12% |
| Quiet slopes, direct | 97.60% | 2.49% | 11.02% |
| Quiet slopes, check both | Irrelevant | 1.91% | 14.05% |

At 3% depth the direct risk reader kept error at or below 10% in both visits on 27 stars. Checking both positions reached 30, and fixed timing reached 31. The direct risk reader missed 7,190 ones. Checking both reduced this to 589, while false ones rose from 644 to 1,261. Timing agreement alone would have missed that tradeoff. The earlier unframed result covered different slots and a different rate.

The fixed-position depth needed for 10% error during calibration had a median of just 0.56%. At these individually calibrated strengths **no star** improved its error rate by 20% in both later visits under any adaptive timing and reader combination, including a linear predictor. An easy, large-amplitude test can conceal weak performance near threshold.

## Tests on the measured laser

At 1% log-gain noise and 10% simulated attenuation, the direct risk reader with the local predictor had 10.78% and 5.88% errors in 102 frames per section. The fixed reader had 10.29% and 7.84%. At the 7.96% calibration depth, the risk reader improved from the fixed control's 14.71% to 13.73% in B and from 15.20% to 11.76% in C. The required 20% relative reduction did not repeat for any adaptive method. This small-sample benchmark uses log differences and a different cadence from the [log-level experiment](../reference_prediction/README.md).

## Replay

Run `python verify.py` here for offline checks on the [plan](plan.json), [trials](trials.csv), [summary](summary.csv), an end-to-end TESS example and exact toy decisions. For full replay prepare the [TESS inputs](../state_slots/README.md#replay) and the [laser cache](../reference_prediction/checks.md). Run `python replay.py` or `python verify.py --cache`. Calibration, missing samples and the frame grid are shared. Counting only complete frames also assumes that both parties know which frames to skip. The experiment gives no estimate of the cost of achieving those conditions.
