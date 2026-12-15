# The 7.44-hour motion of LHS 1817 on the sky

**An orbit inferred from the first 50 Gaia visits predicted the next 64.** The root mean square position error fell from 0.265 to 0.092 milliarcsecond. None of 9,999 scrambled orbital schedules did better. A nearby field star did not show the effect. This is a measurement of the known stellar binary. It helps constrain ordinary explanations of [the unusual infrared variability](../phase/findings.md).

![Later astrometric displacements predicted from the first 50 visits and a separate fit to the entire orbit](orbit.png)

## A clock from the spectrograph

[Winters et al. (2020), Table 5](https://arxiv.org/pdf/2004.11225#page=15) measured orbital motion toward and away from us. We used their 0.30992678-day period and conjunction epoch without adjustment to predict the motion **across** our line of sight. We [fixed the split and statistic](https://github.com/Griboedow/seti-on-a-shoestring/blob/390344f/wobble/protocol.md) before reading the along-scan positions in [Gaia DR4 epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html).

Gaia generally measures only one projection precisely in each visit. We averaged the measurement equations for at least five usable astrometric-field CCDs, including each CCD's direction and barycentric time. The 114 accepted visits used 1,006 CCD measurements out of 122 available focal-plane crossings. Each visit got one vote. We fitted position, proper motion and parallax as in the [Gaia along-scan model](https://arxiv.org/abs/2612.02820). The four extra coefficients describe east and north motion at the sine and cosine of orbital phase.

The early coefficients were fixed for the later visits. The later data supplied their own five ordinary astrometric terms in both fits. Thus the forecast tests the orbital displacement, without requiring the training set to extrapolate proper motion over several years.

| Source | Early / late groups | Early / late visits | Later RMS without / with orbit, mas | Rank including prediction |
|---|---:|---:|---:|---:|
| LHS 1817 | 21 / 15 | 50 / 64 | 0.265 / 0.092 | 1 / 10,000 |
| Nearby field star | 22 / 16 | 55 / 64 | 0.044 / 0.050 | 8,454 / 10,000 |

**Forty of the 64 later visits belong to a single time group.** Every phase scramble moved that entire group together. Dropping the group still improved the later fit by 1.50 mas² in summed squared residuals. Dropping any one of the 36 groups gave the best rank among 1,000 schedules. Those follow-ups retain the original date split. They are sensitivity checks, not independent trials.

[Prediction test](test.csv) · [Later visits](binary_test.csv) · [Field control](field_test.csv) · [Phase shifts](shifts.csv.gz) · [Remove one group](delete_group.csv)

## How heavy is the unseen companion?

**Update.** A [second reduction with a model of the white dwarf spectrum](../photocentre/findings.md) allows a larger optical contribution than the three examples below. It gives about 7.3% of the G light and a mass of 0.804 solar masses under the hydrogen-atmosphere assumption. Both reductions use the same Gaia observations.

Fitting all 114 visits with the four orbital coefficients free gives projected semiaxes of **0.374 and 0.325 mas**. The two phase vectors are 88.54° apart. Purely from the axis ratio this gives a folded inclination of 29.6° for a circular orbit. The ratio alone is sensitive to small errors in both axes.

The radial velocities supply another constraint. The visible star's semimajor axis times sin(i) is 0.0035702 AU. If the companion contributes a light fraction β in Gaia G and a mass fraction B, the photocentre orbit is smaller than the visible star's by the factor 1 − β/B. We fit both senses of rotation and allow parallax and orbital scale to vary together. We use 0.27 ± 0.01 solar masses for the M dwarf from [O’Brien et al. (2026)](https://doi.org/10.1093/mnras/stag1195).

| Assumed white dwarf light in G | Fitted inclination | Fitted white dwarf mass | Central 95% resampling range, solar masses |
|---|---:|---:|---:|
| 0% | 34.44° | 0.681 | 0.625–0.800 |
| 1% | 34.00° | 0.696 | 0.638–0.818 |
| 3% | 33.14° | 0.727 | 0.667–0.856 |

These three light fractions were specified as sensitivity cases. **They are not bounds on the white dwarf's light or mass.** A larger G contribution raises the inferred mass. The fitted parallax is about 61.28 mas. At zero companion light the RMS is 0.074 mas at the fitted inclination, 0.075 mas at the 36.3° rotational estimate and 0.096 mas at the 27.8° ellipsoidal estimate. A physical comparison requires a white dwarf spectrum and luminosity. The motion by itself does not settle that question.

The zero-light masses from training and test periods separately were 0.601 and 0.727 solar masses. Including second and third scan-angle harmonics or keeping only CCDs used by Gaia's core solution gave 0.676 and 0.677. These checks show why a formal error on the combined fit alone would be insufficient.

The [2,000 group resamples](samples.csv.gz) include a shared epoch and period perturbation, projected radial orbit and M-star mass errors. The mass function and projected orbit vary together. We lack the full spectroscopic covariance. We have approximated the slightly eccentric orbit as circular. Stellar activity, shifts in relative light, Gaia calibration and correlations between groups can add errors beyond the [intervals](intervals.csv). These are our estimates from public data, separate from any official Gaia binary solution.

[Free ellipse fit](free.csv) · [Constrained fits and variants](solutions.csv)

## Sensitivity and reproduction

We randomized residual signs by time group and inserted orbits with random orientation and rotation sense at each published inclination. The original prediction rule, using 999 random controls per trial, detected 256 of 256 injections at each inclination and passed 4 of 256 null trials. The conditional zero-light fit chose the closer of the two inclination hypotheses in all 512 injections. This tests an idealized orbit and the measured sampling. It does not test the assumed G-band flux fraction. [All trials](injected.csv) include the injected and measured values.

Run `python obtain.py`, `python equations.py`, `python fit.py`, `python validate.py` and `python plot.py` from this directory. The [archive manifest](archive.csv) gives identifiers and hashes. The retained per-CCD rows for [the binary](binary_ccd.csv) and [control](field_ccd.csv) and the [averaged equations](binary_visits.csv) are available offline. The validation script reconstructs the forecast by a separate linear projection, checks individual permutations and verifies that the period perturbation at the visit center agrees with explicit per-CCD recalculation.
