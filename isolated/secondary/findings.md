# Two eclipses predicted at phases far from halfway

**Ground-based measurements predicted secondary minima in both systems.** At the times selected using ZTF alone, TESS recorded a loss above threshold in six of six measurable events for TIC 256299188 and eight of twelve for TIC 229944268. The same test halfway between primary eclipses gave zero of 15. Two repeating minima at displaced phases favor ordinary eclipsing systems.

![The phase 0.460 and 0.716 predictions compared with TESS. Medians fall inside both windows, with individual event scores and a one-hour sensitivity check.](forecast.png)

## What was known before TESS validation?

The [ground study](../ground/findings.md) obtained both periods without using the TESS fits. The primary of TIC 256299188 is already known as [EMONT V54499](https://doi.org/10.5281/zenodo.24886983). After examining the ground data and comparing the primary results, we [fixed the second phases](../ground/secondary.md) and [specified the TESS test](plan.md). We used all 22 projected cutouts in sectors 40, 41 and 47–55. The 78,878 selected frames were outside the primary-mission TESS fits. Neither period nor timing was updated on this sample.

| Quantity | TIC 256299188 | TIC 229944268 |
|---|---:|---:|
| ZTF period in days | 40.965954 | 22.462614 |
| Predicted secondary phase | 0.460240 | 0.716010 |
| Window width | 9 h | 3 h |
| Measured center minus prediction | +0.76 h | −0.024 h |
| Allowed absolute offset | 2.5 h | 1 h |
| Primary passes | 7/7 | 10/11 |
| Secondary passes | 6/6 | 8/12 |
| Secondary passes with hour blocks | 6/6 | 6/12 |
| Half-phase passes | 0/4 | 0/11 |
| Phase shifts at least as strong | 2/1,000 | 8/1,000 |
| Stacked offset from target | 0.034 px | 0.049 px |
| Stacked offset from tested neighbor | 0.608 px | 0.285 px |

The median in-box deficits were 90.7 and 10.4 e⁻/s, respectively. We included all supported windows in the profile and stacked images, including low scores. The [stack](stack.py) maps detector coordinates to a common east and north grid before averaging. A small offset favors the target region. An unresolved companion can still be responsible.

## Fragility and controls

For timing we used the centroid of the ten-minute median profile above half maximum. For each event we kept the weaker aperture score. At each translated phase we summed those scores and divided by the square root of the number of measured events. The rank comparison includes zero shift, overlapping boxes and primary eclipses. The scores are sensitive to background and correlations. They are not Gaussian detection significances or survey-wide probabilities.

We repeated the comparison after grouping measurements in hour blocks. We also [reprocessed the raw frames](raw_check.py) with a further sky fit. The original flux came from the second plane fit, while the error floor used the final clipped mask. Refitting on that last mask retained six and eight events. Two marginal events at TIC 229944268 exchanged places at the threshold. Sector 48 cycle 38 changed from 5.02 to 4.29 and sector 51 cycle 42 from 4.80 to 5.16. TIC 256299188 sector 41 fell from 31.15 to 6.44. The case for repeated minima is stronger than the classification of every individual event.

| Injection over all phase translations | Event windows | Above five originally | Additional at quarter depth | Additional at full depth |
|---|---:|---:|---:|---:|
| TIC 256299188 | 5,787 | 152 | 3,913 | 5,141 |
| TIC 229944268 | 11,490 | 109 | 28 | 5,983 |

These are repeated windows on the same data. The injected fractional losses were 17% and 8.5% at full depth, scaled to each aperture. The second system has much lower sensitivity to a weak eclipse. Phase displacement is compatible with eccentricity but does not uniquely constrain the orbit. No priority claim or outreach follows.

## Reproduce

[Predictions](../ground/secondary.csv) · [Products](files.csv) · [Apertures](flux.csv.gz) · [Image stamps](pixels.npz) · [All events](events.csv) · [Profiles](profiles.csv) · [Controls](controls.csv) · [Image orientation](orientation.csv) · [Positions](stack.csv) · [Summary](summary.csv)

```sh
export OPENBLAS_NUM_THREADS=1
python isolated/secondary/raw_check.py
python isolated/secondary/verify.py
python isolated/secondary/predict.py
python isolated/secondary/plot.py
```

The first check independently reconstructs the event measurements and timing predictions. The [second](verify.py) checks all 51 event rows, the two phase ranks and the registered images using a separate interpolator. Use `sectors.py --fetch`, `extract.py` and `stack.py --wcs` here to refresh products and detector orientations in a working copy. The orientation step reads the saved differences. Run `predict.py` again to renew both the differences and their [aligned stacks](stack.npz). With the original TESS and ZTF caches, `raw_check.py --zips --ztf` also verifies the time conversions, raw extractions and plane sensitivity.

[Overview](../README.md)
