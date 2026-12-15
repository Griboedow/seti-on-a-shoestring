# A stochastic process matches all four population measurements

**At twice the background rms the frozen receiver made the same final decision in all 192 placements.** It accepted both the tent reference and a stochastic one-step process in 160 placements and rejected both in 32. At unit rms the decisions agreed in 173 of 192 placements. These are new injections on previously studied Green Bank data, with no sky claim.

## Why this control is difficult

The [earlier Gaussian control](../moments/README.md) had a smaller directional moment than the tent reference. Here a three-valued independent input drives a process with one step of memory. The [protocol](protocol.md) gives the probabilities and update. Averaging neighbours then gives the same four ideal population measurements as the tent reference.

| Measurement | Both ideal processes |
|---|---:|
| Common power q | 1/2 |
| Normalized covariance at lag one | 1/2 |
| Normalized covariance at lag two | 0 |
| Normalized directional moment D | 25√6/128 ≈ 0.478416 |

The [numerical check](verify.py) sums over all 243 possible sequences of five inputs. It agrees with these values to within 10⁻¹². The identities apply before the observation noise, phase estimation and finite-window normalization. They do not imply that the processes share a distribution or are indistinguishable by other measurements.

## What the receiver decided

We held the background, frequency, half-length and random frame phase fixed within each comparison. Both references had the same repeating halves and half-sample mixing. The pair search had to identify the correct tile and lag. The shape-only test used those coordinates even if the pair search missed them. Two later target measurements had to pass the shape test and both direction controls had to fail it.

| Input rms | Reference | Pair / 192 | Shape / 192 | Both / 192 |
|---|---|---:|---:|---:|
| 1 | Tent | 143 | 153 | 131 |
| 1 | Stochastic | 143 | 149 | 124 |
| 2 | Tent | 160 | 192 | 160 |
| 2 | Stochastic | 160 | 192 | 160 |

The unit-rms stochastic control exceeded the planned minimum of 96 joint passes. Both references passed in 118 placements, only the tent in 13, only the stochastic control in six, and neither in 55. The gate can recover the repeated structure and still confuse the dynamics that produced it. The six fields and their controls are shared across trials.

[Summary](counts.csv) · [Per-scan measurements](trials.csv) · [Frozen source hashes](lock.json)

Run `python verify.py` here for the enumeration, all gate checks and paired comparisons. To regenerate from the [extension reductions](../extension/README.md), run `python experiment.py run` with the repository environment and then repeat verification. The experiment imports the [unchanged receiver](../moments/evaluate.py) and checks its lock.
