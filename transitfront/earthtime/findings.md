# Does one eclipse follow the Earth's clock?

**None of eight forecasts passed.** A device varying the apparent eclipse time could in principle compensate for Earth's annual motion. One would then recover a constant period at the Earth center for the primary eclipse, even if the secondary eclipse follows the ordinary heliocentric clock. The [plan](plan.md) fixed the timing model and threshold before scoring.

## Timing test

Use phases calculated at t − aL, where t is the reported heliocentric date and L the light-time correction from Earth to the Sun in the star's direction. The prediction is **a₁ = 1 for the primary and a₂ = 0 for the secondary**. We estimate a from the local slope of each eclipse. A broad calibration error common to both minima should usually fail this differential test.

Of 3,189 OGLE systems outside the [previous sample](../shutter/selection.csv), 2,253 had [usable early fits](early.csv). The [eight strongest forecasts](predictions.csv) came from 119 eligible pairs. Four lacked usable later fits. Four could be tested.

| OGLE-SMC-ECL | Later a₁ | Later a₂ | Score required ≥3.5 |
|---|---:|---:|---:|
| 00819 | +0.82 ± 0.70 | −0.24 ± 0.56 | 1.18 |
| 02081 | +1.11 ± 0.36 | −0.72 ± 0.63 | 2.53 |
| 05221 | +0.04 ± 0.13 | +0.19 ± 0.14 | −0.76 |
| 05337 | −0.01 ± 0.16 | −0.09 ± 0.16 | −0.09 |

The [score](checks.csv) takes the weaker of the primary displacement and its difference from the secondary, in estimated error units. At 02081 the primary coefficient was close to one. The secondary missed the allowed interval, and neither component supplied a strong enough contrast. Formal errors hold the fitted derivative and robust weights fixed. Season and stellar variability remain limitations.

## Further checks

The two highest later scores came from SMC720. After the main decision we checked [other stars in that field](neighbors.csv). The median later primary coefficient was −0.014 across 376 stars. This gives no strong indication of a common timing shift. The [quarter-year offset control](shifted.csv) also produced no passes. Uneven seasonal sampling can couple the two annual projections.

For all four, the [separate V exposures](v.csv) favored the ordinary heliocentric clock by smaller χ². At 02081 this was 107 versus 113 on only 27 measurements and two brightness parameters. **Both fits are poor.** The V diagnostic assumed the same eclipse shape across bands and ignored template uncertainty. We [fixed that check](diagnostic.md) after seeing I results and before measuring V fluxes.

[Simulated timing shifts](recovery.csv) of the primary alone passed nomination and confirmation in 53/2,253 trials. Only 1,466 had usable later fits under this insertion. Shifting both eclipses produced zero recoveries. Each inserted system competed against the unchanged early ranking. Most stars lacked useful precision. This is a weak constraint on the proposed geometry.

## Reproduce

From `transitfront/`, use the [project dependencies](../../requirements.txt) and the [shared OGLE archive](../shutter/files.csv) of [Głowacki et al.](https://arxiv.org/abs/2503.15596). The two tests used disjoint star lists.

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py shutter
python earthtime/search.py
python earthtime/search.py --validate
python earthtime/diagnostic.py
```
