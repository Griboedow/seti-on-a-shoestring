# A Doppler shadow fails its photometric forecast

A screen ahead of HD 189733 b and another behind it would block opposite sides of its rotating star. The missing light would move the apparent radial velocity in **opposite directions** and dim the star on **both sides** of transit. We tested this prediction entirely outside the planet's transit.

**Neither TESS campaign saw the predicted pair.** HARPS selected a separation equivalent to 26.13 minutes on each side and a screen opacity of 0.103. It had already failed the velocity checks. The median opacities from the two later campaigns were both −0.004.

![Measured exterior velocity and flux compared with the forecast](forecast.png)

We removed a local constant and slope from the measurements and the predicted signal. HARPS shows individual points with nominal errors within 100 minutes of transit center. The photometric panels show four-minute bins with standard errors across events. The fitted forecast uses the actual sampling. We tested unbinned data.

## How the forecast failed

* We fixed [the geometry](plan.md) in `c44eeb9`. We tested two gray disks of radius 0.07 stellar radii at three equal spacings from the planet. Of 99 velocities on three nights, 48 were sufficiently far outside transit. The best [velocity projection](velocity.csv) was 3.08 in nominal error units at 0.45 stellar radii. One night's fitted opacity was negative. The maximum over all three spacings was at least this strong in 14.8% of 3,420 cyclic shifts and 6.47% of a 65,535-draw block-sign check with a plus-one correction. Both exceeded the 1% cut.
* We froze the [photometric forecast](forecast.md) in `c7f1a90` before testing the light curves. Both TESS campaigns had to return median opacities between 0.0515 and 0.206, sign tails ≤0.01 and positive slopes on both sides. Only 10 of the 23 [individual events](event.csv) had positive estimates. The earlier ground-based curves were noisier. Two records of the same event gave opposite signs.
* The [excluded main transits](planet.csv) give a positive control for sign and timing. Fitted amplitudes relative to the ordinary planet model ranged from 1.08 to 1.16 in HARPS, 0.96 to 1.00 in TESS and 0.80 to 1.00 on the ground. The velocity model approximates a measurement made by cross-correlation with the first moment of missing light.

| [Photometry](campaign.csv) | Exterior / total | Positive series | Median opacity | Upper endpoint | Sign tail |
|---|---:|---:|---:|---:|---:|
| TESS campaign 1 | 428 / 1,053 | 5 / 11 | −0.00424 | 0.0189 | 0.726 |
| TESS campaign 2 | 466 / 1,150 | 5 / 12 | −0.00421 | 0.0602 | 0.806 |
| Bakos ground data | 194 / 420 | 2 / 4 | 0.215 | — | — |

The upper endpoints use order statistics with at least 97.5% one-sided coverage **per campaign** under independent transits with a common median. Shared stellar rotation, spacecraft systematics, the previously fitted clock and upstream wōtan flattening can violate the model. The curves constrain an apparent signal in processed data. They cannot rule out a structure that changed during the intervening years.

## What else could pass?

[Changing limb darkening, moving the templates by two minutes or widening the masks](checks.csv) left the photometric failures intact. Dropping local velocity slopes produced a striking control at 0.54 stellar radii with upper ranks 0.00175 and 0.00757. That check was retrospective. Trends estimated from just 30 points too far out for any tested shadow could by themselves produce 0.126 of its apparent opacity of 0.229. [Blue and red velocities](trend.csv) disagreed in sign, and [both TESS medians](other.csv) at 0.54 were negative. The [extra velocity series](trend.md) reuse HARPS observations.

[Fixed-cut simulations](recovery.csv) use the observed null thresholds. In a second [calibration](nested.md) we recalculated the velocity ranks inside each simulated dataset. With independent signs by 15-minute velocity block and whole TESS transit, no ordinary trial passed both stages in 4,096 draws. The table shows [joint passes](nested.csv) out of 4,096 for each pair. The last column falls because the frozen selection rejects fitted opacities over one, including noisy estimates of a truly opaque disk.

| Spacing in stellar radii | τ = 0.10 | τ = 0.25 | τ = 0.50 | τ = 1 |
|---|---:|---:|---:|---:|
| 0.36 | 0 | 952 | 3,198 | 2,132 |
| 0.45 | 103 | 2,739 | 4,096 | 2,074 |
| 0.54 | 372 | 3,550 | 4,096 | 2,057 |

At the forecast scale recovery was only 103/4,096 and only 68 of those chose the correct spacing. **A single-sided shadow can fool the original rule.** A fully opaque trailing disk alone passed 1,008/4,096 times. Retrospectively requiring the two partial photometric slopes to agree within a factor two removed all the single-sided passes in these simulations. This measures a narrow failure mode under the chosen noise model. Dust, stellar activity, asymmetric disks and pipeline artifacts remain possible contaminants.

After archive access returned we checked the [CaRM paper](https://doi.org/10.1051/0004-6361/202142353), [binary planet and exomoon velocity signals](https://doi.org/10.1088/0004-637X/758/2/111) and [transiting starshades](https://doi.org/10.1093/mnras/stx1078). Our comparison transfers detached exterior signatures from velocity to two photometric campaigns.

## Reproduce

From `transitfront/` use the repository environment. The scripts verify Git blob IDs and SHA-256 for [the primary files](files.csv) and [the control files](extra_files.csv).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python outriders/archive.py
python outriders/velocity.py
python outriders/light.py
python outriders/recovery.py
python outriders/nested.py
python outriders/checks.py
python outriders/trend.py
python outriders/test_shadow.py
```
