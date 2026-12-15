# Can the clock be found in the flickering light of MV Lyrae?

**The preferred word phases were 4, 1 and 0 in three Kepler months.** No stable six-cadence boundary was detected. The test was insensitive even to strong simulated signals. A receiver could read about 80% of the added bits when told the boundary, but recovered both the clock and its exact phase in just 2 of 24 trials.

The [shutter experiment](../sample_gate/README.md) selected MV Lyrae from its first 8,192 exposures per visit. We used the remaining 113,184 rows for this follow-up, including 104,113 good measurements. We also screened simultaneous Kepler observations of V1504 Cyg and V344 Lyr. See the [fixed protocol](protocol.md) and [coverage amendment](coverage.md).

## Observations

| Visit | Good exposures | Complete groups per phase | Best SAP phase | Rank at A phase | Rank of best among six |
|---|---:|---:|---:|---:|---:|
| A | 30,986 | 2,322 | 4 | 0.224 after selection | 0.224 |
| B | 35,643 | 3,640 | 1 | 0.851 | 0.543 |
| C | 37,484 | 4,885 | 0 | 0.845 | 0.056 |

The rank is the fraction as large or larger among 999 independent chunk rotations plus the observation. Each phase retained the same valid groups, and the score compared the first three measurements with the last three. The apparent 0.035 at phase 4 in A without accounting for phase selection became 0.224 after taking all six into account. Both flux reductions picked the same winners. Neither comparison target repeated a signal at the target phase. The reductions share their input photons.

The constraint is narrow. A six-frame word here lasts about 353 seconds **in the spacecraft sampling grid**. A barycentric clock could move across those boundaries. A detector shutter could also create this effect. There are no optical carrier phase measurements in these data. The [clock table](clock.csv) gives a phase of a candidate pattern in the integrated brightness.

## Simulated sensitivity

| Schedule | Contrast | A, B and C bit accuracy with supplied timing | Correct A phase and rank | Full recovery |
|---|---:|---|---:|---:|
| Alternating | 1 | 80.5%, 83.5%, 79.9% | 2/24 | 2/24 |
| Alternating | 0.5 | 68.0%, 69.9%, 67.7% | 0/24 | 0/24 |
| Alternating | 0.25 | 59.4%, 60.1%, 59.4% | 0/24 | 0/24 |
| Constant within each word | 1 | 50.0%, 50.3%, 49.8% | 0/24 | 0/24 |

No blind positives occurred with independent frame choices, a reset phase each chunk or zero contrast. The first phase guess was exactly right for 15/24 full-contrast messages. Five guesses were one frame late and four were one frame early. Only two met the acquisition ranks in A. In ten trials the A-selected phase was correct and passed the B and C requirements without enforcing the acquisition rank.

The alternating selector chooses early or late in each of six pairs. When consecutive bits agree the same alternation continues across a word boundary. When bits differ, exactly one gap becomes two source ticks instead of one or three. That boundary contains useful information that the current statistic discards.

The synthetic word lasts **twice as long** as the search word. This is the shortest replay that can use two actual measurements for the two possible halves. The stricter initial mask left no usable A chunks in this replay. After inspecting only the available coverage we lowered the minimum number of complete groups per synthetic chunk from 30 to 10. The observational test retained 30. The trials in [injections.csv](injections.csv) repeat the same measured light curves and quantify no general exclusion limit.

## Reproduction

Run `python verify.py` here for an offline replay from [the paired fluxes](series.npz) with the cadence origins and source hashes in [observations.csv](observations.csv). `python verify.py --raw` also compares all nine reductions from the existing Kepler cache. `python verify.py --fetch` retrieves missing files from the [original manifest](../reference_prediction/sample.csv) and checks their full SHA-256 digests. Both the [initial design](plan_initial.json) and [amended design](coverage_lock.json) are verified.
