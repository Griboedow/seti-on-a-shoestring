# Could a regular pulse disappear from the stellar light curve?

**There were too few events to predict a real clock.** We did find a severe bias in simulated timing recovery. A period that predicted enough later pulses to pass the search often failed to predict the true clock. Using the full exposure intervals restored 1,343 of 1,600 stable simulated clocks at 30% occupation.

![Timing drift and correct transfers for window and interval estimators at 30% occupation](clocks.png)

## Search in removed charge

The [on-target screen](../dropped/findings.md) required a residual brightening after Kepler's cosmic-ray correction. This [complementary search](plan.md) required a nearly quiet corrected star instead. Positive charge restored to its median footprint could be an optical pulse, a particle or an instrumental disturbance. The clock period was unknown.

| Stage | Usable fields | Exposures | Particle flags | Quiet with flags | Passing image | Most on one star |
|---|---:|---:|---:|---:|---:|---:|
| [Q2–5](early_coverage.csv) | 55 | 632,946 | 14,261 | 12,738 | 10 | 2 |
| [Q6–9](late_coverage.csv) | 56 | 605,313 | 12,356 | 10,876 | 3 | 1 |

The ten [early images](early_events.csv) were spread over seven fields. None reached six events. The [frozen list](forecast.csv) thus had no clock to transfer and there was no period fit on real data. The [later table](late_events.csv) was opened after this decision. These fields overlap the other Kepler tests.

## How a good score predicts the wrong clock

We simulated a pulse every 0.75–12 d with random skipped sweeps on the real timestamps of 50 stars. With 2% flashes on 30% of sweeps, a search over 434,201 periods gave **375 later passes in 800 trials, but only one correct transfer**. We require both the right phase and at most one exposure of period drift over 800 days. The winning window includes 1.5 exposures. For the same event count the ranking improves up to the longest period still allowed. Even small timing errors then accumulate. [Initial results](recovery.csv)

A pulse arriving inside a long exposure has an interval of possible times. Intersect the period ranges from all pairs of occupied cycles, and take the midpoint. This uses no later event. On [new draws](correction_plan.md) the two predictions were met. In the 30% stable case the median absolute drift among the 1,521 feasible forecasts fell from 1.905 to **0.150 exposure**. Correct transfers more than doubled. The counts below include every draw, including those with no forecast.

| Sweep occupation | RMS jitter in exposures | Feasible interval | Original correct | Midpoint correct |
|---|---:|---:|---:|---:|
| 10% | 0 | 1,045 | 0 | 768 |
| 30% | 0 | 1,521 | 0 | 1,343 |
| 30% | 0.12 | 568 | 258 | 681 |
| 30% | 0.40 | 100 | 680 | 702 |

Each row uses 1,600 injected clocks. [Counts](intervals.csv) · [Paired records](interval_trials.csv.gz)

The original estimator sometimes improves with jitter because the wider spread of arrivals can fill the window and reduce its edge bias. The interval method reverts to it if no common solution exists. Neither test knows how often the pipeline would actually remove a flash. Leaving a quarter of the signal in the corrected pixels let just one of 51,519 planned injections through the quiet-star selection. None of the 800 scrambled real series could form a forecast with so few hits. That provides no useful estimate of contamination in richer fields.

## If the clock wanders

On [new trials](soft_plan.md) we refitted a straight line to nearby pulses if the exposure intervals had no common solution. With 0.12 cadence of independent jitter, correct transfers rose from 1,423 to **2,635 of 3,200**. The increase was 37.9 percentage points (35.4 to 40.3 by resampling stars). At 0.40 cadence it was 23.9 points (22.1 to 25.7). Both passed the specified margins. Refitting gained three stable transfers without losing any. A smooth oscillation in arrival time changed this picture. The refit helped at one year but **lost 145 net** at two years, with 267 gains against 412 losses. [Six cases](soft.csv) · [Paired trials](soft_trials.csv.gz)

## Which period is identifiable?

We gave the analysis the correct pulse identities, cycle numbers and orbit amplitude and period. Even with this advantage the finite exposures often admitted two clocks whose periods were too far apart for a single estimate to be correct for both. The [test](ambiguity.md) certifies this with explicit clock pairs. It disregards missing pulses. Counting only the 128 phases tested, with a slightly narrowed exposure, gives lower bounds.

| Simulated light-time delay | Eligible early series | Ambiguous early | Ambiguous using both spans |
|---|---:|---:|---:|
| None | 1,525 | 404 | 20 |
| 499 s, annual | 1,526 | 753 | 45 |
| 792 s, two years | 1,523 | 1,266 | 113 |

With a two-year wave the fraction dropped from **83.1% to 7.4%**, meeting both predictions. Two combined series in each orbital case missed every grid solution and are included in the denominator. The test only addresses the period tolerance. It does not imply a guarantee of correct timing in every remaining case. [Counts](ambiguity.csv) · [Witnesses](ambiguity_trials.csv.gz)

![Two clocks fit all early simulated flashes but miss every later one.](ambiguity.png)

For illustration take one of the widest early intervals that narrows to under half a tolerance unit, using at least 40 early hits. On the timestamps of KIC 5972334, draw 3020, two periods **21.68 seconds apart** fit all 45 early flashes and neither fit any of the 33 later ones at the assigned cycle numbers. These are simulated pulses. The later span broke this ambiguity. We did not compare schedules at fixed exposure count.

Direct [inversion of the delay](exact.md) on 512 phases gave 1,272 early and 115 combined cases for the two-year wave and no empty grids. Cycle numbers are relative, up to a common shift. We modeled a cadence as a continuous rectangular window. In the actual Kepler files a long cadence combines 270 integrations separated by readout gaps, with a live fraction near 92%. These bounds describe the simulated timing geometry. They do not measure actual sensitivity to flashes that fall between reads.

## Reproduction

In the [project environment](../requirements.txt) with a C++17 compiler, run `python extract.py --restore` and `python clock_search.py`, followed by each command with `--late` added. Run `python recovery.py`, `python correct.py`, `python soft.py`, `python ambiguity.py`, `python witnesses.py`, `python verify.py` and `python plot.py`. The large period scans cache completed stars under `scratch/`. The verifier checks the rapid fold against explicit windows, the interval fit against linear programming and the saved per-trial decisions.
