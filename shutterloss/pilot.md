# Two crowded TESS pairs

During the archive interruption only two of 240 [planned targets](targets.csv) had both early light curves in the cache. Neither passes the required 50% target contribution. Treat this as a check of the pipeline and its failure mode. **There is no sky constraint here.**

| TIC | Sector | Target fraction | Aligned two-minute groups | Usable fast samples | Robust fast SAP scatter |
|---|---:|---:|---:|---:|---:|
| 2515421 | 43 | 0.307 | 13,587 | 27,222 | 5.48% |
| 4600989 | 42 | 0.110 | 7,646 | 14,490 | 2.58% |

All complete, quality-selected groups matched the predicted times. Requiring four adjacent groups on each side reduced coverage further. Eight times the scatter already exceeds the 15% depth ceiling in both pairs. A complete two-second loss of the target would remove only about 3.1% and 1.1% of the total fast aperture light respectively. Even a synthetic 10% loss of the total light passed **0 of 512** trials when the slower product retained none of it. [Coverage](pilot_coverage.csv) · [Trial counts](pilot_recovery.csv)

Run `python pilot.py` and `python verify.py` with the project environment. For a full search the [plan](plan.md) calls for `python acquire.py`, `python contrast.py`, `python decisions.py`, then freezing the early forecasts before running the three scripts again with `--late`. A partial archive cannot supply a common-time veto from stars it lacks. [Next check](response_plan.md) examines a range of source rates and the nonlinear detector response.
