# Does an eclipse seen from behind have the predicted color?

**Two delayed pairs recurred in I. Neither passed the V prediction.** An older survey reproduced one pair with the original approximation for the eclipses. Replacing that approximation by overlapping stellar disks nearly removed the older signal.

A reflector behind an eclipsing binary would see the foreground and background stars exchange places. Both echoes should arrive at a common delay, with the first echo carrying the second eclipse's color and vice versa. The [equations](plan.md) cancel the different projected overlaps. They assume neutral reflection, uniform surface brightness, a narrow optical path and a viewing direction close to the back of the system.

We selected 1,234 previously untested systems in [OGLE-IV SMC fields](https://arxiv.org/abs/2503.15596). Of 1,222 with enough early I exposures, 786 had two measurable direct dips and 738 allowed delayed templates. We [froze eight forecasts](predictions.csv). All eight had [later I coverage](later.csv) and six had [V coverage](color.csv).

## A repeatable modeling error

| System and epoch | Original apparent losses | With direct stellar disks |
|---|---:|---:|
| 01194, early I | 1.89%, 2.67% | 0.80%, 0.86% |
| 01194, later I | 1.94%, 2.89% | 0.72%, 0.65% |
| 01194, older survey I | 1.14%, 2.15% | −0.10%, 0.29% |
| 05354, early I | 0.83%, 0.83% | 0.87%, 0.23% |
| 05354, later I | 0.45%, 1.31% | 0.52%, 0.25% |
| 05354, older survey I | 0.48%, 1.43% | 0.48%, 0.58% |

These are fits at fixed positions, in units of each catalog's maximum flux. The original model used time-symmetric Gaussians for the direct eclipses. Their shapes also influence the fitted continuum far from eclipse. We fit [limb-darkened disks](disks.csv) on early I and refit only their depths and the baseline in other data. The [shape check](controls.md) was chosen after seeing later I. It was frozen before V and the older observations. Free impact parameters and an uncertain flux budget make this a shape comparison. The fits do not determine stellar parameters.

![Apparent flux losses near the forecast phases after subtracting two alternative direct eclipse models](residuals.png)

Each point shows a later I observation after fitting the ordinary eclipses alone. The dashed curve shows the frozen prediction. The [alternative models](models.csv) reduce the later direct-only RMS residual from 2.18% to 1.52% in 01194 and from 1.23% to 0.86% in 05354. Comparing [neighboring phases](local.csv), the two 01194 central medians were only 0.36% and 0.30% below the fainter adjacent window. In 05354 neither median was below both neighbors.

The later I sign-test ranks were 0.00140 and 0.00145. Repeating an incorrect profile can defeat sign randomization. In V, the predicted opposite-star colors improved scaled squared error by 2.29 and 0.28 against zero return, below the required 9. Against preserving the original stars' colors, the changes were −1.60 and +0.12, below 4. In 01194 the equal widths and exactly opposite centers make 0.60 and 0.10 cycles equivalent in I with the echoes exchanged. Floating-point rounding selected 0.60 in the frozen search. The [shorter lag](ambiguity.csv) also fails V.

## A third epoch and two survey simulations

[OGLE-III](https://arxiv.org/abs/1310.3272) provided 759 earlier I measurements for 01194 and 686 for 05354. Their field numbers, star IDs and positions agree. The earlier catalog flags 01194 as a distance candidate. None of the accepted epochs overlap OGLE-IV. Under the [fixed historical test](history.md), 01194 [passed I again](history.csv). Its second delayed loss fell to 0.29% ± 0.42% with the [disk profiles](old_profiles.csv). In 05354 the first of the two historical I features missed the individual strength requirement. Both lacked full historical V coverage using the frozen ephemeris.

We [simulated paired catalogs](null.md) with **no reflected light**, keeping the same timestamps and 30-day residual sign changes. Across 256 catalogs each, the Gaussian model produced four later I passes in all, the uniform disk model 44. Two or more passed together in zero and two catalogs respectively. The disk simulation of 01194 alone [passed nine times](null_stars.csv). The [counts](null_draws.csv) illustrate sensitivity to ordinary eclipse shape. They are conditional on estimated direct templates and residuals, and cannot assign a discovery probability.

## Sensitivity and scale

[Inserting copies](recovery.csv) of 10% and 30% of the direct stellar brightness gave 30 and 174 I recoveries across 738 systems. Requiring V left **zero and seven**, respectively. One 30% preserved-color control also passed. Only 333 inserted positions allowed both validation measurements. The median predicted color separation in the V data with adequate V sampling was just 0.51 and 1.54 formal noise units. Effects of stellar colors and dilution limit this test sharply. The [injections](insertions.csv) hold the direct shapes, baseline and uncertainties fixed.

The 0.60-cycle delay of 01194 would correspond to about 2,880 AU for a single return path directly behind the source, modulo a whole number of orbital periods. At 0.10 cycles the shortest distance is about 480 AU. A passive reflector returning 8% of one star's flux at equal surface brightness would need an apparent emitting area at least 8% of that star's projected disk, even before losses. These are geometric illustrations. Neither a collected fraction nor the presence of a reflector has been established.

## Reproduce

From `transitfront/` with the [project dependencies](../../requirements.txt), retrieve the [OGLE-IV](../shutter/files.csv) and [OGLE-III](archive.csv) inputs. The estimator details are in [conventions.md](conventions.md).

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py shutter
python farside/archives.py
python farside/test_profiles.py
python farside/early.py
python farside/validate.py
python farside/photospheres.py
python farside/validate.py --color
python farside/controls.py
python farside/recovery.py
python farside/population.py
python farside/history.py
```
