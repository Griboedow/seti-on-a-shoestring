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

## Reproduction

In the [project environment](../requirements.txt) with a C++17 compiler, run `python extract.py --restore` and `python clock_search.py`, followed by each command with `--late` added. Run `python recovery.py`, `python correct.py`, `python verify.py` and `python plot.py`. The two simulations cache completed stars under `scratch/`. The verifier checks the rapid fold against explicit windows, the interval fit against linear programming and the saved per-trial decisions.
