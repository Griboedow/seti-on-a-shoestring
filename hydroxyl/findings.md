# HD 219134 b near 1665.5 MHz

**One radio trajectory beat the comparison direction in every one of the first 16 pairs. It won only two of the eight reserved pairs.** The same trajectory also failed on a separate date. None of the five selected orbits and frequencies passed either confirmation test.

![Contrast toward HD 219134 b for every discovery and held-out pair](pairs.png)

Each box compares the power along the same physical trajectory when the Green Bank Telescope looked at HD 219134 and at another star shortly afterwards. Plus signs mean a higher response toward HD 219134. The two columns per date on the left went into selection. We [published the predictions](https://github.com/Griboedow/seti-on-a-shoestring/commit/040bb3d) before retrieving radio power for the third pair on each date or the separate June observation.

## What changed when we searched many orbits?

The [earlier band](../eight/findings.md) revealed a severe sensitivity problem. A single nominal orbit loses a moving narrow line as the velocity error grows. In a [noise-free test](../bank/findings.md) of 1,000 circular orbits, the median retained signal-to-noise ratio in the reserved scans rose from 18% to 88% with a bank of 59,411 orbits. This comes at a cost. Across 10,001 frequency steps we inspected 594,169,411 correlated combinations. Selecting the best can produce excellent apparent consistency even in noise.

In the fresh band around the [hydroxyl landmark](protocol.md) the five selected target scores ranged from 4.98 to 5.47 under direct summation. The corresponding combined reference scores were all negative, from −2.49 to −1.91. Both features helped these trajectories win. Those target scores cannot be read as single-trial significances.

| Trial frequency (MHz) | Orbit | Positive in selection | Positive in third pairs | Third-pair target rank | Third-pair contrast rank | June target rank |
|---:|---:|---:|---:|---:|---:|---:|
| 1665.45160 | 33960 | 15/16 | 3/8 | 38.89% | 51.58% | 58.13% |
| 1665.58148 | 19463 | 16/16 | 2/8 | 81.15% | 78.27% | 24.99% |
| 1665.42298 | 58060 | 15/16 | 4/8 | 42.92% | 54.12% | 87.01% |
| 1665.58756 | 1753 | 13/16 | 2/8 | 90.49% | 99.23% | 37.22% |
| 1665.41390 | 7191 | 14/16 | 5/8 | 32.16% | 22.35% | 98.59% |

Upper rank fractions count frequency translations at least as strong as the fixed prediction. Smaller is better. The [protocol](protocol.md) required at least six positive third pairs and top 1% ranks for both the target and the contrast, plus a reference veto. The best June target rank was roughly one in four, far outside the top 5% requirement. Four of the five June responses were weaker than at least one of the six reference scans. The remaining one was negative in the first half of the target scan.

The June scan took place **before** the eight main dates. The third pairs share observing dates with the selection pairs. The time split is a holdout within this experiment on an existing public archive. Other bands from these observations and the survey hit lists were already known.

### Data and computational checks

- [Forecast by scan](expected.csv) · [all early frequency maxima](maxima.csv) · [frozen orbit parameters](predictions.csv) · [input hashes](lock.json).
- Direct results for [selection](fit_scores.csv), [the third pairs](third_scores.csv) and [June](june_scores.csv). The per-scan, per-integration and offset-profile CSV files are included for each split.
- The [interpolation check](interpolation.csv) compares 15 scan and orbit combinations against direct convolution. Recomputing the selected trajectories directly changed their selection scores by at most 0.11. The follow-ups used direct summation throughout, with no change to the orbit, frequency, drift or timing.
- The [measured-noise challenge](recovery.md) recovered 29 of 60 artificial lines with the bank, zero with the single nominal orbit and 43 with the exact track supplied. Thirteen incorrect alternatives passed the third pairs before failing on the separate June date.

### Reproduction

Use the [velocity solution](../velocities/findings.md), [bank design](../bank/findings.md) and the [Breakthrough Listen public archive](https://breakthroughinitiatives.org/opendatasearch). Exact URLs, times, pointings and frequency windows are in [forecast.csv](forecast.csv). Downloading uses byte ranges. Retain the supplied CSV files and their ordering.

Run these commands from this directory. The discovery calculation evaluates the whole bank and writes checkpoints in local scratch storage. The full recovery challenge is much slower.

```sh
python archive.py fit
python motions.py
python surfaces.py
python search.py --check
python search.py
python validate.py --forecast
python validate.py fit
python archive.py third
python validate.py third
python archive.py june
python validate.py june
python figure.py
python recover.py
```

These results address a steady, narrow emission line moving with the centre of one planet on approximately circular trajectories in a 200 kHz reference interval. Other frequencies, intermittent radiation, extra acceleration, rotation and different orbital shapes remain open.
