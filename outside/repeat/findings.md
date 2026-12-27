# Does the 2025 dip predict a repeat of HD 139139's K2 sequence?

**No convincing match. This test would usually miss a repeat at the original depth.** At the reported TESS time, only 2 of 17 testable alignments passed when we added the K2 dips to the data. Doubling their depths raised recovery to 16 of 17.

![Scores for all 28 K2 alignments and recovery of injected companions in TESS Sector 91](repeat.png)

## Which observations overlap?

The [MAST footprint](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=234.27555&dec=-19.143) returned only TESS Sector 91, camera 3, CCD 2 in 2025. A [CHEOPS archive](https://dace.unige.ch/cheops/) search within 0.01° of (234.27555°, −19.143°) gave 30 file keys. V0200 and V0300 are two versions of the same 15 visits in [Alonso et al., Table 1](https://arxiv.org/abs/2310.10332), all in 2021–22. Neither observed the [2017 K2 events](https://arxiv.org/abs/1906.11268) simultaneously, and CHEOPS missed the TESS epoch entirely. We used CHEOPS visit metadata only.

[The Mysteries Department](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) already searched TESS for individual dips. They reported a marginal 2.2 h feature at BTJD 3778.5485 and a small background change. Our fixed local box measured a 367 ppm deficit there in the [QLP light curve](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/s0091/0000/0000/7065/2803/hlsp_qlp_tess_ffi_s0091-0000000070652803_tess_v01_llc.fits) and 414 ppm in its SAP column. Both use the same TESS photons. The feature was selected in these data and the two stars are unresolved.

## Predicting the other dips

A returning group of occulters with fixed spacings and projected speed would reproduce the **relative timing** of its dips. The [recorded plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/080775a/outside/repeat/plan.md) matches each [K2 event](../../smear/events.csv) in turn to the reported TESS time. We masked ±0.15 days there and measured only the other predicted events. The 7,556 good samples cover 17.49 days of nominal exposure. Gaps left [17 alignments](anchors.csv) with four to eight measurable companions each.

For each alignment we took the median of measured depths divided by K2 depths. We repeated the whole search at 512 other timestamps, masking both the real and trial anchors. The cutoff is the larger of 0.5 and the 99th percentile of [control maxima](controls.csv).

| Flux and direction | Best anchor | Score | Cutoff | Controls matching or exceeding |
|---|---:|---:|---:|---:|
| Detrended dips, primary | 10 | 0.510 | 1.320 | 273/512 |
| Detrended brightenings | 17 | 0.881 | 1.082 | 29/512 |
| SAP dips | 11 | 1.278 | 1.793 | 19/512 |
| SAP brightenings | 21 | 0.528 | 1.092 | 228/512 |

The stronger SAP match depends on processing. At the predicted event 14 for anchor 11, [the local depth](companions.csv) changes from +643 ppm in SAP to −243 ppm after detrending. Overlapping controls do not reproduce the original candidate selection or give a discovery probability.

## What could have been seen?

We added boxes with 200 s exposure overlap to the delivered light curves. Each [recovery](sensitivity.csv) requires the injected alignment itself to beat the fixed search cutoff.

| Depth relative to K2 | At the candidate, detrended | At shifted times, detrended | At the candidate, SAP |
|---|---:|---:|---:|
| No injection | 0/17 | 6/8,215 | 0/17 |
| 1× | 2/17 | 1,001/8,215 | 1/17 |
| 2× | 16/17 | 8,086/8,215 | 16/17 |
| 5× | 17/17 | 8,215/8,215 | 17/17 |

This gives leverage on a deeper, rigidly repeating sequence. Injections occur **after** pipeline processing and assume the same observed depth ratios across bandpasses and apertures. Actual dips may be attenuated, diluted, reshaped or shifted. The test leaves random recurrence and the origin of the K2 events open.

## Reproduce

Run in this directory with NumPy, pandas, requests, Astropy and Matplotlib.

```sh
python replay.py --check --archive
python verify.py
python plot.py
```

[The analysis](replay.py) downloads and checks the QLP FITS by SHA-256 on first use. Drop `--archive` for cached replay. Drop `--check` to regenerate the tables. [The independent check](verify.py) uses full time masks and adds boxes directly to every exposure for the reported time. It checks all companion counts, eligible scores, and both sets of recovery counts there. [The figure](plot.py) uses the saved tables.

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
