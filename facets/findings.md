# One of twelve flashes repeated. A transit explains it.

We searched 65.4 million two-minute measurements of 255 stars with 283 transiting planets. A reflecting plane tied to a circular orbit predicts a flash duration from the apparent size of the star. We tested 360 possible orientations per planet before masks and coverage cuts.

**TOI-1408 b** passed in all nine later sectors. [Correcting the transit clock](../clockwork/findings.md) removed the apparent flash. [Kepler](../precedent/findings.md) found no persistent counterpart at the four testable positions on its own stars.

[Selection](protocol.md) · [Twelve predictions before later retrieval](https://github.com/Griboedow/seti-on-a-shoestring/blob/8acd98b/facets/predictions.csv) · [Validation](checked.csv) · [Population](population.csv)

## TOI-2322 b

At phase 2/3, **13/13** early sectors were positive, then **8/14**. The median fell from +227 to +27 ppm. The later upper rank was 0.3385. Two [extra sectors](../clockwork/second.csv) gave +249 and −54 ppm.

Removing the [21.28-day stellar rotation](https://arxiv.org/abs/2508.18094) and its first harmonic separately per sector [left +204 and +50 ppm](rotation.csv). A simple rotation wave does not explain the entire early peak. A [local quadratic baseline](event_summary.csv) gives +107 ± 48 then +43 ± 42 ppm in corrected flux, +74 ± 40 then −22 ± 34 in aperture flux. These are means and standard errors over 25 orbits in each half. The early signal would require approximately the projected area of the whole planet as a perfect reflector.

## Sensitivity

[One artificial pulse per planet](efficiency.md) at a time, before filtering. The real search selected among 26,926 eligible early combinations. Trials included the subsequent independent test.

| Peak or projected disk fraction | Selected | Recovered out of 283 |
|---|---:|---:|
| Zero | 0 | 0 |
| 50 ppm | 13 | 7 |
| 150 ppm | 92 | 84 |
| 500 ppm | 216 | 200 |
| 1% | 18 | 16 |
| 10% | 95 | 90 |

Only 7/179 [small planets](recovery.csv) passed for a 10% reflector. The [group prediction](population_plan.md) failed for both 253 eligible stars and the 151 whose selected planet was small. The search gives little information about small reflectors.

Run `retrieve.py` and `survey.py`, then both with `--late`. Run `inject.py --plan`, `inject.py`, `inject.py --late` and `rotation.py`. Use the committed catalogue and target lists to retain the original split. [Numerical checks](checks.json) · [Early files](early_files.csv) · [Later files](late_files.csv)
