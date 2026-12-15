# Can three reads show that the oscillator kept running?

**A predictable relation across packet boundaries rejected an imitation that passed all the local tests.** A scheduled rotation passed the basic receiver in 64/64 ideal trials and 64/64 trials on measured backgrounds. Requiring a second phase increment to be three times the first reduced both counts to zero. A continuous doubler with perfectly alternating commands passed every test. Carrier continuity leaves the information content of the commands unresolved.

This follows the [missing-read experiment](../gap_clock/README.md). Here the four-tick clock and first packet are known. With reads 0, 1 and 3, the local phase displacement $R$ can come from either a negative doubler or a passive oscillator with twice the kick. At free transitions form $E_j=2q_j+q_{j+1}$. On adjacent packets, $B=E_{t+4}-E_{t+3}$ and $F=E_{t+3}-E_t$ should have fixed phases $\mu$ and $3\mu$. Estimate $\mu$ early in each band and carry it forward. Also check that $A=q_{t+1}-q_t$ varies enough to exclude simple rotations and short repeats.

In a contiguous noiseless run the exact $R,B,F$ identities are **necessary and sufficient** to fill the missing phases with an affine-drive negative doubler. The [proof](theory.md) gives the construction, alternative mechanisms, finite-sample moments and a sixfold ambiguity of the optional fourth read. The [locked protocol](protocol.md) uses less stringent averages under noise. It follows earlier work on these same bursts and the same selected pump trajectory.

## What passed

Counts below require both bands and both time intervals. The basic receiver includes displacement, slope dispersion, lag two and $B$. The primary receiver adds $F$ and a fourth-harmonic repeat test at lag two. The last column also checks lag 31. The optional fourth read is scored separately in the [full results](trials.csv).

| Source or inserted model | Ideal local displacement | Ideal basic | Ideal primary | Primary on all three bursts | With lag 31 on all three |
|---|---:|---:|---:|---:|---:|
| Shared random commands | 64/64 | 64/64 | 64/64 | 64/64 | 64/64 |
| Passive double kick | 64/64 | 0/64 | 0/64 | 0/64 | 0/64 |
| Scheduled rotation | 64/64 | 64/64 | 0/64 | 0/64 | 0/64 |
| Reset each packet | 64/64 | 0/64 | 0/64 | 0/64 | 0/64 |
| Repeated eight-read table | 64/64 | 0/64 | 0/64 | 0/1 | 0/1 |
| Two-packet carrier, fresh signs | 64/64 | 8/64 | 0/64 | 0/64 | 0/64 |
| 31-packet carrier, fresh signs | 64/64 | 64/64 | 64/64 | 64/64 | 0/64 |
| Continuous carrier, alternating commands | 64/64 | 64/64 | 64/64 | 64/64 | 64/64 |
| One simulated pump trajectory | 64/64 | 64/64 | 64/64 | 1/1 | 1/1 |

In the later ideal interval the scheduled rotation scored 0.973 on $B$ and 0.149 on $F$, against a 0.70 minimum for each. The corresponding random-message values were 0.992 and 0.987. The [scores](scores.csv) give the median across trials after taking the less favorable band for each metric. The fourth harmonic removes the fresh signs from the carrier repeat test at this kick size. Testing only two lags leaves longer or different tables unresolved.

Unrelated commands in the two bands, a 95% positive drive and an unforced doubler each failed the displacement criterion every time. All three passed the optional fourth-read checks alone every time. Those checks probe the return law even in the absence of shared information. The [pump](../pump_window/README.md) contributed one numerical path. Its 64 ideal observations vary the read noise and affine phase, with no new oscillator trajectories.

## Nançay coverage and sky

The [interleaved frequency sums](../repeat_sky/protocol.md) give the phase of $Q+iU$, twice the polarization position angle. Each sample is 16 µs and each assumed packet spans 64 µs. We retained the [previous chronological cuts](../bright_grid/selection.json). Entries separated by a slash are early and late counts. The last three columns use the **unmodified** later observations.

| Burst | Eligible packets | Adjacent pairs | Lag 31 pairs | $B$ / $F$ | Concentration of $A$ | Sign agreement |
|---|---:|---:|---:|---:|---:|---:|
| B1 | 168 / 296 | 167 / 293 | 137 / 262 | 0.987 / 0.979 | 0.996 | 54.1% |
| B2 | 105 / 155 | 103 / 154 | 74 / 124 | 0.990 / 0.990 | 0.998 | 42.6% |
| B3 | 62 / 112 | 61 / 111 | 31 / 81 | 0.982 / 0.975 | 0.996 | 46.4% |

**None of the bursts or matched blanks passed.** The smooth sky phases produce strong $B,F$ agreement by themselves. Their $A$ concentration exceeds the 0.45 ceiling and the sign agreement falls below 80%. All six intervals have [sufficient coverage](coverage.csv), including the optional checks. Native lags use packet starts exactly 4, 8 or 124 ticks apart. Only the two endpoints need to qualify. For instance, compressing B1 late would invent two extra adjacent pairs. A missing slot 2 alone never removes a primary packet.

The synthetic replays add an angle to the entire measured polarization vector, rotating the noise as well. Exact free-edge identities then leave the measured $B,F$ projections unchanged after the early fit. These are conditional receiver tests on three reused backgrounds. They provide no estimate of the power of a separate emitter, population false-alarm rate or sky prevalence. The deterministic table and pump each have one insertion per burst. Random models use 64 trial indices with a separate realization per burst and a joint pass only when all three pass. The blanks use the on-source masks.

## Reproduce or use on another record

Run `python -B verify.py` here with NumPy and the sibling inputs listed in [plan.json](plan.json). It verifies the hashes, recomputes every table offline and independently checks a direct forward orbit, the erased phase reconstruction, finite lag moments, affine invariance, native indices and loss of coverage. No pump integration or raw archive download is needed.

```python
import numpy as np
from receiver import evaluate, support, visibility

# on and off are complex arrays with shape (2, ticks) on an intact time grid.
good = visibility(on, off)
exposures = [counts for _, counts in support(good, cut)]
decisions, halves = evaluate(np.angle(on), good, cut)
result = decisions["primary"]  # None if unavailable, otherwise one bool per trial
```

The cut is the first native index of the later interval. Set missing ticks false in the simultaneous mask and preserve their positions. The receiver accepts radians with shape (2, ticks) or (trials, 2, ticks) and a common one-dimensional mask. Each required count must reach 24 in both halves. Missing support gives an unavailable decision, never a rejection. The synthetic dropout check leaves 40 eligible packets and 39 lag-two pairs per half but zero true adjacent pairs.

The observations are from D. M. Hewitt et al., [Dense forests of microshots in bursts from FRB 20220912A](https://arxiv.org/abs/2308.12118), [data release](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The earlier repository reduction subtracted blank means, normalized and split the channels, and summed Stokes parameters. This analysis derives angular scores, matched controls and simulated rotations from those sums.
