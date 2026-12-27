# When a single dip repeats

**In our four-star follow-up, Gaia and TESS recorded three dimmings at the same time.** All three have evidence of ordinary repeating eclipses. A fourth star has a repeating dimming but insufficient TESS data around the original Gaia observation. No event here establishes an artificial signal.

The most useful result concerns **where we looked for normal light**. A star in eclipse can still be dim in the frames just before and after a measurement. Subtracting those frames can remove the eclipse. In a separate [test on known variables](baseline/findings.md), nearby reference frames recovered 0 of 13 dimmings. Distant frames recovered 11. With equal numbers of frames, moving the references increased the measured deficit by at least half the predicted loss at 11 of 13 Gaia times and zero of 92 shifted times.

A [simulation on the same images](baseline/findings.md#when-do-both-methods-miss-the-event) found that nearby frames worked well at one hour. At four hours the nearby test missed every simulated eclipse and the distant test found 80 of 92. Both missed every 48-hour event.

![Three dim scans falling inside long TESS minima, with small difference images marking the source positions.](sky/matches.png)

## What happened to each star?

| TIC | Recurrence | Independent evidence | Limit |
|---|---|---|---|
| [256299188](january/findings.md) | 40.966 days | Gaia and TESS saw the same loss. A ZTF forecast predicted 6/6 measurable secondary minima in later TESS data. | The primary is [EMONT V54499](https://doi.org/10.5281/zenodo.24886983). In two other exposures ZTF split the stellar image into two detections each. |
| [229944268](ground/findings.md) | 22.463 days | Both space telescopes saw the loss. ZTF predicted a second minimum at phase 0.716. TESS supported 8/12 events. | Six pass with hour blocks. Two marginal cases change under another sky fit. |
| [375033106](south/findings.md) | 63.354 days | TESS agreed with the Gaia visit and recorded two predicted later dips. A further [low-background test](late/findings.md) passed in sector 98. | The initial 67-day prediction failed. Its replacement used the Gaia time in training. |
| [150322222](repeat/southern.md) | About 21.5 days | Gaia resolves the deep loss on this star. All three reserved TESS predictions for that sequence passed. | [Roth et al.](https://doi.org/10.3847/1538-4365/ae5b6c) already list two events at two nearby positions. The weaker sequence has an uncertain host. |

The periods describe the timing of the observed minima. Some may differ from the physical orbital period. Additional seasons from one telescope can test a prediction independently of fitting. They still share an instrument. Only a separate observatory can check an instrument-specific defect.

## How we looked

1. **Start from rejected observations.** [Outlier counts](gaia/findings.md) led to 2,448 Gaia stars and 12 color-supported single dips. A [separate four-region search](sky/findings.md) read 276.9 million rows for 8.7 million sources. It showed that requiring outliers in both color catalogs misses 17 of 111 three-band losses dominated by rejected G measurements.
2. **Ask another instrument at the same instant.** The short test failed. The [January extension](january/findings.md) and [longer windows](sky/hours.md) were exploratory. We then [fixed a paired test](baseline/plan.md) before examining a different set of TESS targets. [The result](baseline/findings.md) separates the effect of reference timing from sample size.
3. **Predict before opening later observations.** The [first TESS fits](repeat/findings.md) excluded the original sectors. Separate [ground fits](ground/findings.md) predicted [two secondary minima](secondary/findings.md). The [southern recovery](south/findings.md) used the original timing and passed [a later sky test](late/findings.md). [Published periods and blend checks](repeat/southern.md) prevented a duplicate claim.
4. **Try the same idea in other archives.** [K2](kepler/findings.md) lost light across 21 of 22 stars in one exposure as their images moved. [Flagged ZTF observations](palomar/findings.md) gave no TESS match in 14 usable tests. [NEOWISE](infrared/findings.md) gave none in five. Short signals can be diluted by the much longer comparison exposures. The K2 archive run covered only 388 of 5,867 targets.

## Reproduce the checks

From the repository root in a Python 3.12 environment, install the [study dependencies](requirements.txt) and run the [offline verifier](verify.py).

```sh
python -m pip install -r isolated/requirements.txt
python isolated/verify.py
```

The check uses the archived tables, light curves and image samples. Each study gives its own archive instructions. The saved regional sample checks retained stars, while verifying the full rejected population requires [repeating the bulk scan](sky/methods.md). Diagnostic ranks include overlapping shifts. They are not independent false-alarm probabilities. No priority claim or outreach is warranted.

[Project](../README.md) · [Results](../RESULTS.md) · [Previous work](../SKIPPED.md) · [Research practice](../AGENTS.md)
