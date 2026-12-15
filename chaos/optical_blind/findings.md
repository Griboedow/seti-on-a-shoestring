# Can a receiver learn both the optical clock and a brightness rule?

**No observed star passed.** Of 93 stars, 70 had enough usable data for a two-sector test. Even the closest pair of estimated periods differed by 1.43%, outside the 0.5% tolerance. In simulated signals on those kinds of data, the receiver could find a clock without identifying the dynamics. It recovered a repeated nonlinear relation in 16 of 48 trials at 0.3% peak brightness modulation. Shuffled and periodic controls passed the clock checks in 67 of 72 trials and the full test in none.

## What the receiver had to learn

The [first optical search](../optical/findings.md) supplied the receiver with three possible durations and a precise fold. Here the [detector](detector.py) receives the light curves and no list of transmitter periods or maps. It searches for regular changes of level over **5–24 minutes**. Squared differences between consecutive good exposures reveal when transitions tend to occur, even with no periodic pattern in the levels themselves. Each sector supplies its own strongest estimate of the period and phase. A harmonic can win.

At that clock, we use only exposures fully inside the inferred symbol, and only uninterrupted blocks of 64 symbols. For each of signed and absolute detrended brightness, the detector learns a correction to a two-lag linear regression in 16 bins of current brightness rank. It selects a representation on held-out blocks of sector A, then fits that representation on all of A. We saved [the predictions](forecast.csv) and [the actual coefficients](models.json) before opening B for this analysis. The [plan](protocol.md) records the prior literature, selection and thresholds.

In sector B the model must improve on **both** the linear predictor from A and a linear fit allowed to use the B outcomes. We measure the reduction in mean squared error divided by outcome variance. Gains must exceed zero, reversed-time gain and forward sky-background gain by at least 0.025 in corrected and uncorrected aperture flux, in both A's held-out half and B. These two flux products share exposures. Each partition estimates its own ranks. This tests a transferable conditional mean in a batch of photometry. It does not reconstruct the full physical equations or decode the bits.

## Stellar observations

We used the last two sectors by number per star in the [original follow-up manifest](../../sync/manifest_holdout.csv) whenever two were available. All 93 B visits and 56 A visits were outside the first optical test. The [earlier burst search](../../sync/findings.md) had already used this archive. There was no new observing campaign.

| Selection step | Stars left |
|---|---:|
| At least two follow-up sectors | 93 |
| A crowding fraction at least 0.8 | 86 |
| Eight intact 64-symbol blocks at the estimated A clock | 73 |
| Enough blocks at the independently estimated B clock | 70 |
| Both clocks strong and within 0.5% | 0 |
| All transfer and control checks | 0 |

The [70 evaluable pairs](validate.csv) span 4.55–61.91 pc using [the project distances](../../sync/forecast.csv). The median B record supplied 1,364 within-block triples. We evaluated transfer even for weak clocks. No eligible A or B visit met the clock power threshold of 20. The closest period match was TIC 188640759, at 13.42 and 13.61 minutes, with negative gains. The largest B score was 0.00184 on TIC 401532771. Its A score was −0.00573 and its clock changed by 12.26%. In the same chosen representation the largest reversed-time B score was −0.00128.

Six B records beat all 19 spectrum-matched controls on corrected flux gain alone. None met the other gates. The surrogates keep the exact set of ranks in each block. Median relative error of the non-DC Fourier magnitudes was 5.42% across visits. These are conditional comparisons after clock acquisition. They do not establish a survey-wide significance level or cover every source of stellar variability.

## Recovering a relation never supplied to the fitter

We tested 24 pairs drawn by a fixed identifier hash after the crowding cut. All subsequent losses stay in the denominator. The [generator](inject.py) picked independent signs for the data and updated magnitudes using either a discontinuous two-branch map with widths 0.37 and 0.63, or a three-branch zigzag with widths 0.21, 0.52 and 0.27. Neither rule appears in the detector. Random initial phases and noninteger periods of 6.62–18.43 minutes in A were hidden from it. Every B period was 0.3% longer. The drift case also changes the period by 0.1% over each visit.

| Added signal | Correct and strong clock pair, skew | Full recovery, skew | Correct and strong clock pair, zigzag | Full recovery, zigzag |
|---|---:|---:|---:|---:|
| 0.1% peak | 5/24 | 1/24 | 5/24 | 0/24 |
| 0.3% peak | 16/24 | 6/24 | 17/24 | 10/24 |
| 1% peak | 22/24 | 14/24 | 21/24 | 17/24 |
| 1% peak with drift | 20/24 | 13/24 | 20/24 | 15/24 |

Full recovery requires all gates and a period within 0.5% of the injected central duration in both sectors. The same 24 stars supply every row. [All 264 trials](recovery.csv) include controls that have a genuine clock. Permuting symbol levels before exposure integration left 44 of 48 clock pairs passing, including two at half the true duration. A smooth periodic waveform with three harmonics passed the clock checks 23 times out of 24. **None of these 72 controls passed nonlinear transfer.** This is a small calibration on reused backgrounds. It cannot establish the false-alarm rate for all astrophysical or instrumental signals.

![Transitions in the original sector 38 photometry and after adding a simulated 0.3 percent signal. The line shows the sector 8 fit applied to each set of held-out inputs.](transfer.png)

For illustration, TIC 260636511 gave the strongest minimum score among successful 0.3% zigzag trials. In the actual photometry the strongest estimates were 10.53 and 9.91 minutes. With the injected waveform they moved to 18.363 and 18.418 minutes. The A and B scores rose to 0.212 and 0.240. On the same pair an equally bright skew signal yielded accurate clocks but failed nonlinear transfer. This is a demonstration of sensitivity and model dependence, with no evidence of an original transmission.

A positive result would still need pixel-level, nearby-star and instrument checks. Even genuine nonlinear prediction can reflect natural variability. This method assumes a stable amplitude clock with resolvable transitions and a low-order conditional mean. Rapid optical carriers, arbitrary chaotic dynamics and encrypted symbols can evade it. The simulations preserve real noise and gaps but approximate exposures as boxcars and bypass photon counting, sky extraction, pipeline filtering and barycentric clock corrections.

## Reproduce

Use the [project environment](../../requirements.txt) and run from this directory. The test suite also works offline on the saved tables.

```sh
python survey.py forecast
python survey.py validate
python inject.py
python figure.py
python -m unittest -v test_blind
```

[The loader](data.py) reuses the recorded identity and FITS hash metadata in the read-only local sync cache. If unavailable, it retrieves the corresponding public TESS products from the MAST S3 mirror into local ignored scratch space and verifies their SHA-256 values. Periods in the tables are in 120-second cadences and phase is in cycles. The clock power is squared Fourier amplitude divided by the summed squared centered change energy. A score is the smaller forward gain margin over the strongest control across the two flux reductions. In the injection table, a blank surrogate count means that an earlier gate already failed.
