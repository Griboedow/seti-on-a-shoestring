# Does one light source disappear in both eclipses?

**None of 1,900 measured binaries needed more than ±3% variation of the individual stars to pass a simple flux-budget check.** Just one would fail for perfectly steady stars. In OGLE-SMC-ECL-08705 the two minimum fluxes together fell 2.47% short of a conservative out-of-eclipse reference. Allowing ±1.25% stellar variation removes the discrepancy to rounding. Tidal distortion can produce this effect.

## Why this test works

For two steady stars each foreground star remains visible in one eclipse. The sum of both minima must at least equal the flux outside eclipse. Constant positive background helps satisfy this inequality. A third light source hidden by **either** star, or an ordinary change in stellar flux with orbital phase, can break it. Our [test](plan.md) uses the faintest of four reference windows as Q. The raw deficit is f(0) = 1 − (M₁ + M₂)/Q. A positive value with a ±3% allowance requires a raw deficit above 5.83%.

We started with 2,407 previously unexamined non-contact binaries in [OGLE-IV SMC fields](https://arxiv.org/abs/2503.15596). Of 1,900 with [early I coverage](early.csv), the [12 highest](predictions.csv) were checked at fixed phases. Nine had adequate later I and eight adequate V. Every [covered check](checks.csv) had a nonpositive raw deficit.

The leader, with a period of 6.6166 days, lacked coverage for formal confirmation. [Its later primary](windows.csv) had three nights against four required. One V reference had only one night. The sparse later I estimates give 0.308 + 0.662 against Q = 0.966, reversing the early sign. Relaxing the error limit from 0.15 to 0.50 mag in a [diagnostic](coverage.csv) restored two later primary measurements and left this result unchanged. Early fluxes on both sides of each minimum were brighter. The [catalog remarks](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/remarks.txt) contained no entry for the system. Crowding, variable stars and reference-image errors remain possible.

## Two distorted stars suffice as a caution

We [fit the early observations](physics.md) and froze [three predictions](models.csv) before opening later observations. All use two luminous photospheres alone. Distorted stars present less projected area along the line of centers. Even with equal masses, exact conjunctions and quadrature give a **2.61% apparent deficit** in this model. Real timestamps miss the deepest moments.

![Later I observations against three predictions, and simulated raw deficit at the early cadence](forecast.png)

Left, the three [fixed curves](forecasts.csv) against 233 later measurements. Right, medians and central 95% ranges of 10,000 early residual simulations at fixed windows. The vertical dashed line marks the actual early deficit.

| Early model | Ideal f(0) | Early sampling, noiseless | Later mean absolute error | Simulations reaching +2.47% after a local center scan |
|---|---:|---:|---:|---:|
| Spheres | −0.48% | −7.10% | 0.0592 | 0.70% |
| Equal masses, distorted | +2.61% | −3.91% | 0.0574 | 4.04% |
| Free mass ratio, distorted | +10.38% | −0.90% | 0.0559 | 8.52% |

In a descriptive [paired bootstrap](paired.csv) of 37 later 30-day groups, the equal-mass model's error improvement over spheres was 0.00184 in catalog flux units, with a central 95% range of 0.00083–0.00294. The free fit pushed the mass ratio to 4.70 with nearly equal radii and very weak limb darkening. Its shape is illustrative. A unique physical solution would need better photometry and spectroscopy. The [simulations](comparison.csv) neglect time correlations and selection among 1,900 systems. They show how selecting a low secondary minimum inflates the deficit. They give no survey false-alarm probability.

We minimized a smooth absolute loss at scale 0.075. Projected ellipses use a linear intensity law with analytic integration along one sky axis. Increasing the quadrature from 48 to 192 nodes on the other axis changed flux by less than 0.00003 over 1,000 phases. Uniform-sphere overlaps agreed with analytic areas within 0.000002 in flux.

## Sensitivity

Only 1,408 of 1,900 systems had adequate later I coverage and 753 had both later I and V coverage. [Inserting a steady source](recovery.csv) hidden in both eclipses gave the following conditional recoveries.

| Fraction of total reference flux | Stable I | Also confirmed in V |
|---|---:|---:|
| 10% | 0 | 0 |
| 30% | 27 | 19 |
| 50% | 919 | 564 |

No source hidden only at primary passed. These tests hold the estimated eclipse centers, sampled times, errors, cuts and nominal V fraction fixed. They assume complete disappearance throughout both central windows. Even a luminous source can evade this test if the eclipses are partial. The null result gives little information about small or intermittent sources.

## Reproduce

From `transitfront/` with the [project dependencies](../../requirements.txt), retrieve the [same public OGLE archive](../shutter/files.csv) used for a disjoint sample. Catalog ephemerides use the full mission. The epoch and color checks share the telescope and calibrations.

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py shutter
python twice/test_windows.py
python twice/search.py
python twice/binary.py
python twice/search.py --validate
python twice/compare.py
python twice/diagnostics.py
```
