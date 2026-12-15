# Could TESS see a slow optical message carried by a chaotic signal?

**No star passed in two sectors.** We could test 178 of 248 nearby stars at the symbol duration selected in a separate visit. The best setting for injections at unknown phase was one symbol every eight minutes. We recovered a simulated peak modulation of 0.2% on 10 of 24 real star pairs there. At 0.05% or below we recovered none at any tested duration.

## What the camera could see

Imagine an unresolved light source with a steady baseline, brightening and dimming around it. Each new level follows a tent map or its reflection, selected by a sign. After removing the baseline, the magnitude of the next level follows the same V-shaped rule for either sign. That makes a specific prediction even without the bit sequence. The [plan and prior work](protocol.md) give the model and fixed cuts. A fold can also arise without any message. Its detection would require independent checks of the pixels, stellar variability, timing and source location.

We used [TESS two-minute photometry](https://heasarc.gsfc.nasa.gov/docs/tess/data_pipeline.html) of the same stars previously used in a [flash search](../../sync/findings.md). Each integrated measurement loses optical phase. The search needs persistent plateaus slow enough to resolve, stable timing and an appreciable contribution to the total flux. A source at 0.2% peak modulation would have to supply at least that much mean light relative to the measured stellar flux for this symmetric additive model. A full-range swing would span 0.4%. This is a demanding brightness requirement for a faint source beside a star.

## From two visits to a prediction

The [first visit](forecasts.csv) selected a duration per star. We then evaluated the same duration in [a separate sector](validation.csv), allowing a new phase. The two sectors need not be in calendar order. We used one predetermined validation sector per star. Corrected and uncorrected aperture light curves share exposures, so agreement is a pipeline check. The independent repetition comes from the different sector.

| Minutes per symbol | A with enough complete blocks | A selected this duration | B could test it | Passed both |
|---:|---:|---:|---:|---:|
| 2 | 227 | 21 | 21 | 0 |
| 8 | 226 | 76 | 74 | 0 |
| 16 | 188 | 130 | 83 | 0 |

Crowding removed 21 stars in A and four more in B. Gaps or short runs prevented 45 other checks in B, including 43 of the 16-minute predictions. One missing cadence breaks a whole 64-symbol block. The 178 complete pairs span 4.31–99.08 pc and had a median 1,764 usable within-block transitions at the selected B phase. The shorter records and additional phase choices at 16 minutes give noisy maxima more chances to win. Selection counts do not measure the prevalence of a clock.

We required positive correlation with the predicted fold, stronger forward than backward, in both flux products. The minimum of the four quantities had to reach 0.15. The largest A score was 0.0657 on TIC 229559617, with inadequate B coverage at 16 minutes. The strongest testable pair was TIC 339959145, with 0.0536 in sector 27 and 0.1004 in sector 36. Reversing time and repeating selection yielded 170 testable pairs and no passes. These are effect-size checks without a calibrated false-alarm probability.

## Which observations actually worked?

Each cell reports the number of star pairs out of 24 with the correct duration selected in A and a pass in both visits. The same 24 pairs were used throughout. We added simulated signals to the archived photometry, keeping the real gaps, noise, aperture dilution and background. The phases and orbits differ between A and B. See the [trial records](recovery.csv).

| Injected condition | 2 min | 8 min | 16 min |
|---|---:|---:|---:|
| 100 ppm, unknown phase | 0 | 0 | 0 |
| 500 ppm, unknown phase | 0 | 0 | 0 |
| 2,000 ppm, unknown phase | 0 | 10 | 5 |
| 2,000 ppm, aligned to exposures | 7 | 11 | 5 |
| 2,000 ppm, 0.5% longer symbols | 0 | 8 | 4 |
| 2,000 ppm, shuffled symbols | 0 | 0 | 0 |

- **Time resolution matters.** A two-minute symbol can straddle two exposures. Aligning the edges recovered seven pairs. Four exposures per symbol gave more tolerance to an unknown start time.
- **A repeated clock can be wrong.** Three of the 24 random-phase 16-minute injections at 2,000 ppm passed both times at eight minutes instead. One shuffled sequence passed A at half the duration and failed B. No shuffled sequence passed both.
- **Concrete usable fields.** In sectors 25 and 16 of TIC 207492082 (6.48 pc), an eight-minute injection at 2,000 ppm scored 0.408 and 0.431. Original scores were both within 0.001 of zero. In sectors 73 and 60 of TIC 88228576 (16.83 pc), the same experiment scored 0.529 and 0.520. The original scores were 0.034 and −0.013. These fields demonstrate sensitivity to added light.

One orbit per condition on 24 stars gives a coarse comparison. The simulated boxcar exposures use the spacecraft cadence grid. They omit extra photon noise, variations of the integration window, barycentric timing and filtering by the telescope pipeline. The experiment sets no population limit and has little leverage on other mappings, weak or intermittent sources, or signals faster than a cadence.

## Reproduce

From this directory with the [repository environment](../../requirements.txt), run the following in order.

```sh
python survey.py forecast
python survey.py validate
python recovery.py
python -m unittest -v test_fold
```

[fold.py](fold.py) reads the [A](../../sync/manifest_discovery.csv) and [B](../../sync/manifest_holdout.csv) manifests and [frozen stellar parameters](../../sync/forecast.csv). It checks the stored FITS identity and hash metadata when reusing local sync extracts. On a clean checkout it downloads required FITS products from the public MAST S3 mirror into the ignored local scratch directory and checks SHA-256 against the manifests. The [tests](test_fold.py) use the saved results and synthetic data and can also run offline.

In the output, m is measured in cadences. A zero in a max_blocks column means that no phase reached 12 complete blocks, including cases skipped for crowding. Empty columns correspond to durations omitted from the B search. When forward and reverse predictions differ, coverage can be shown for both durations. Each score uses only its own forecast. The branch and background cuts are in [the plan](protocol.md).
