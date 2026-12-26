# Does an angular pulse pattern survive a microlensing peak?

**No prediction passed the move from Chile to South Africa and Australia.** For a point lens, the image angle turns fastest around maximum magnification. This changes the predicted separation of flashes from a fan of equally spaced beam directions. The [plan](plan.md) fixed 96 sectors per revolution and a bright width of a quarter sector. Only the common origin was free.

The [catalog cut](selection.csv) selected 197 events. We downloaded 130 before the archive returned HTTP 503. We [fixed the usable list](conventions.md) before scoring. The other 67 events were untested until service returned. We then used the [prespecified continuation](more/plan.md) without pooling the rankings. Of 130 events, 72 had enough Chilean nights at some origin before the maximum, and 69 satisfied the early coverage and sign cuts. The [six highest early scores](predictions.csv) fixed the dates of the post-peak tests at two other sites.

| Event | Positive / usable site-nights after maximum | Score | Upper rank |
|---|---:|---:|---:|
| KMT-2024-BLG-0388 | 2/3 | −1.06 | 0.710 |
| KMT-2024-BLG-1176 | 3/4 | 0.21 | 0.408 |
| KMT-2024-BLG-0764 | 6/15 | −0.52 | 0.646 |
| KMT-2024-BLG-0462 | 5/7 | 1.27 | 0.148 |
| KMT-2025-BLG-0306 | 2/6 | 0.12 | 0.460 |
| KMT-2024-BLG-0199 | 1/4 | −0.28 | 0.632 |

The early leader fell below four usable nights. The best later event, KMT-2024-BLG-0462, gave positive sums at both sites. Independent origin shifts per night matched or exceeded it 14.8% of the time against a cutoff of 0.5%. The same origin with constant spacing in time scored 0.98. [All scores](checks.csv) depend on observing gaps, atmospheric changes and the point-lens model. Catalog parameters used all sites, and a more complex lens can distort the clock.

## Why timing accuracy matters

[Adding pulses](recovery.csv) to observed samples gave 6/130 recoveries at 3% brightening and 21/130 at 10%, including the nomination step. **A 1% error in u₀ t_E left zero recoveries at either strength.** For this perturbation the maximum angle error is about 0.285°. Its sign reverses across the peak. A phase learned on one wing could then miss by 0.57° on the other, exceeding the 0.469° half-width. Recovery is conditional on the existing sampling, catalog trajectory and image processing. The null result is weak for uncertain trajectories or faint sources.

## Independent continuation after the server recovered

All 67 remaining archives became available. In Chile, 30 events had at least four useful nights and 29 met the sign and coverage requirements. We [froze three predictions](more/predictions.csv). All three [had post-peak coverage](more/checks.csv) and failed. The best upper rank was 0.128 for KMT-2025-BLG-3253. The South African sum was negative there.

The [additional simulation](more/recovery.csv) recovered 5/67 and 13/67 for nominal 3% and 10% changes. The 1% timing perturbation left one 3% recovery in KMT-2025-BLG-1345 and zero at 10%. The isolated [3% outcome](more/insertions.csv) illustrates the effects of noise and selection. Across the two separately ranked samples, **none of nine forecasts passed**. We recovered 34/197 nominal 10% insertions and zero with the timing perturbation.

## Reproduce

From `transitfront/` with the [project dependencies](../../requirements.txt), retrieve the [original](files.csv) and [remaining](more/files.csv) archives and rerun. The events contain several site files. Selection reads Chilean light curves only. [Night-level conventions](conventions.md) cover overlap, missing phases and weighting.

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py gain
python gain/search.py
python gain/search.py --validate
python archive.py gain --remaining
python gain/search.py --remaining
python gain/search.py --remaining --validate
```

[Kim et al. (2016), JKAS 49, 37](https://ui.adsabs.harvard.edu/abs/2016JKAS...49...37K/abstract) describe the survey. This research has made use of publicly available data (https://kmtnet.kasi.re.kr/ulens/) from the KMTNet system operated by the Korea Astronomy and Space Science Institute (KASI) at three host sites of CTIO in Chile, SAAO in South Africa, and SSO in Australia. Data transfer from the host site to KASI was supported by the Korea Research Environment Open NETwork (KREONET).
