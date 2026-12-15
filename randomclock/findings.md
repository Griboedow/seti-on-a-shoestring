# HD 139139 • can the same objects account for multiple dips?

**At most two disjoint pairs of dips fit different circular orbits in one common plane under the specified tolerances.** That accounts for four of the 27 events in the test. Randomly reassigning the measured shapes at the same times produced two or more matches in 49,115 of 49,999 trials. The observed pairings give no evidence of coordinated motion or technology.

There is a useful physical constraint. When four objects really did cross twice in a simulation of this particular configuration, recovering as few matches as in the published data was very rare. There is also a limitation. The test often failed to flag a statistically unusual **excess** even when it recovered many planted pairs. Those are different questions.

![Published dips, ten viable pairs and the distributions under shuffling and injection](returns.png)

## From a measured pair to a possible orbit

I used only [published measurements](events.csv) from [Rappaport et al. 2019, Table 1](https://backend.orbit.dtu.dk/ws/files/192642324/stz1772.pdf#page=4). The authors flagged event 2 as suspect because of its depth and a thruster firing. The [protocol](protocol.md) and transcription were [published before the calculations](https://github.com/Griboedow/seti-on-a-shoestring/commit/028bea2). The star and the shape measurements were known when the idea was chosen. The observations were never a blind discovery sample.

Each hypothesized object has its own period. It must have crossed the disk of star A exactly twice in the 81.8862 days between the first and last reported centers. Its period equals the separation of the two observations. Kepler’s law sets the orbital speed. A transit’s depth estimates the radius of a compact dark body, and its duration then constrains the orbital inclination via the length of the path across the star. The test asks how many different pairs can share one inclination. The projected orientation of the orbit on the sky is unmeasured.

**An example of a failed pairing.** Dips 1 and 18 have identical central durations of 1.14 hours. Their separation of 48.0829 days and weighted depth of 237 ppm imply a radius ratio of 0.0154 in the adopted model. Even the shortest complete transit at that period lasts about 1.87 hours. A still shorter path would place part of the body outside the stellar disk at mid-transit, invalidating the depth-to-size relation. Those two dips fail this particular full-crossing model. Grazing events remain possible under different assumptions.

| Cumulative requirement | Eligible pairs before removing conflicts | Maximum pairs with no shared events |
|---|---:|---:|
| Two consecutive events, with no third center inside the interval | 132 | 13 |
| Also consistent durations and depths | 29 | 6 |
| Also consistent with a complete circular transit, allowing a different inclination per body | 10 | 3 |
| Also sharing a single inclination | Varies with inclination | **2** |

The [pair table](edges.csv) includes all 132 time-compatible possibilities, including the failures. Six of the ten geometrically viable pairs require event 20, whose duration is only weakly constrained at 0.95 ± 0.63 hours. A single event can be used once. Exhaustive enumeration leaves only [three tied two-pair assignments](assignments.csv). All contain dips 10 and 21. Their measured durations of 4.22 and 4.21 hours are strikingly alike. The possible second pair is one of 3 and 20, 4 and 20, or 11 and 25. None of these alternatives implies a unique orbital solution.

For the illustrated assignment, dips 4 and 20 imply 55.4662 days and dips 10 and 21 imply 42.1665 days. The two allowed inclinations overlap from 88.9493° to 88.9741°. At 88.9617° the modeled durations are 2.30 and 4.40 hours. The interval quantifies compatibility under our rule and carries no posterior probability.

## How often does a random catalog match?

The primary comparison keeps every time fixed. Each shuffle exchanges the measured depth, duration and both shape errors as one bundle among sites in the same half of the interval. I discarded overlapping nominal events and repeated the full assignment and inclination search on every accepted shuffle. This controls the large number of possible pairs, including the freedom to reuse different assignments across trials. It also retains the observed difference in shapes between the earlier and later data.

| Result of the full search | Accepted shuffles |
|---|---:|
| Fewer than two pairs | 884 |
| Exactly two pairs | 22,883 |
| More than two pairs | 26,232 |

The [upper rank including ties](ranks.csv) is **0.98232**. The predeclared rule required at least three pairs and an upper rank no greater than 0.01. Both conditions failed. Nearly half the shuffles (23,767 of 49,999) produced at most two pairs. The [null distribution](null_counts.csv) is discrete, and many trials tied the observation. This rank is a comparison with reshuffled events, with no interpretation as the probability that the observed dips are random.

Removing the time stratification gave 0.9901 and dividing the time span into four equal intervals gave 0.9356. All [model variants](variants.csv) returned the same maximum of two pairs. These include restoring event 2, both stellar radius limits, using a pointlike duration convention, and changing the shared duration allowance from the nominal 5% to 0% or 10%. The pointlike convention allows six independent pairs before imposing a shared plane, illustrating sensitivity to the contact definition. [All 2,000 timing perturbations](timing_jitter.csv) also retained the primary maximum.

## What the simulations can and cannot distinguish

Each of [1,800 mock catalogs](mock_scores.csv) used the same 27 observed times. For each planted object I assigned two eligible events, used the same true depth and circular transit duration in both and applied independent errors drawn with the catalog’s reported standard deviations. The selected bodies shared an inclination. The remaining shapes were permuted within each time half. Each catalog was tested against 199 new shuffles of its own measurements.

| Genuine pairs | Median maximum recovered | Catalogs with at most two matches | Catalogs passing the excess test |
|---:|---:|---:|---:|
| 0 | 3 | 131/300 | 0/300 |
| 2 | 3 | 138/300 | 2/300 |
| 4 | 4 | 0/300 | 1/300 |
| 6 | 6 | 0/300 | 3/300 |
| 8 | 8 | 0/300 | 8/300 |
| 10 | 10 | 0/300 | 28/300 |

The [counts](mock_counts.csv) and [Wilson intervals](power.csv) show why a blanket exclusion would be wrong. The maximum can include chance pairings or swap the identities of genuine ones. With ten genuine pairs the median maximum recovered was ten. Even then the chance comparison flagged only 9.3% of the catalogs (95% interval 6.5–13.2%). The shuffles retain the same population of long, related durations and similar depths and can often fit many alternative pairs. For those ten-pair mocks the median upper rank was 0.255. The score is a maximum count and gives no extra credit for fitting any one pair particularly well.

A [separate follow-up](precision.md) after the original simulations measured how often **four** genuine pairings produced as few matches as observed. I added it because zero cases in 300 simulations still gives a 95% Wilson upper endpoint of about 1.26%. The extra runs changed no rule or assignment on the published data. The [results](precision.csv) were as follows.

| True geometry in these additional simulations | Cases with at most two matches | Fraction and 95% Wilson interval |
|---|---:|---:|
| Common inclination | 2 / 20,000 | 0.010% [0.0027%, 0.0365%] |
| Independent projected inclinations scattered by 0.20° around a common value | 84 / 20,000 | 0.420% [0.339%, 0.520%] |

The second row still requires that all four bodies make full transits. The increase illustrates the sensitivity to modest tilts. Both fractions are conditional simulation frequencies, dependent on the injected shapes, viewing angles, chosen times and noise. They are **not** confidence limits on the number of real objects. Two actual repeaters remained easy to hide in these experiments.

## Scope and reproducibility

This test constrains a specific explanation for the schedule. It does not establish that the dips are astrophysical. The data do not identify which member of the visual pair dimmed. A second host, missed returns, changing depths, limb darkening, orbital eccentricity, strong timing variations or errors in interpreting total duration could all weaken the constraint. Even a geometrically allowed assignment could be dynamically unstable. Conditioning on the published events does not measure detection efficiency. These results have no bearing on the existence of an isolated one-time crossing.

[Rappaport et al.](https://doi.org/10.1093/mnras/stz1772) studied repeated periods and several orbital models. [Schneider](https://arxiv.org/abs/1910.02846) considered two appearances and an eccentric belt. The calculation here jointly enforces all the period-dependent chords and uniqueness of assignments. [Alonso et al.](https://arxiv.org/abs/2310.10332) searched later CHEOPS observations. After the protocol was written, I located the fuller [2025 Scigliani et al. meeting abstract](https://baas.aas.org/pub/2025n2i160p17/release/1) and the [2026 abstract](https://scixplorer.org/abs/2026AAS...24720808S/abstract?ads_compat=1&fromADS=true). They describe pixel-level instrumental tests. No pixel or light-curve data enter this calculation.

From this directory use Python with NumPy, pandas, SciPy and Matplotlib. The reference run used Python 3.14.3, NumPy 2.4.4, pandas 3.1.2, SciPy 1.18.1 and Matplotlib 3.11.2. All inputs are included. No network access is needed. The primary numerical code is in [orbits.py](orbits.py). The random generator is PCG64 and the seeds appear in the output tables or the scripts. A full numerical rerun takes several minutes on one CPU.

~~~sh
python run.py
python sensitivity.py
python precision.py
python verify.py
python plot.py
~~~

For a quick check on the supplied tables run just the last two commands. [The independent checks](verify.py) reconstruct the contact times from projected three-dimensional circular motion, solve for inclination numerically, and enumerate all subsets of the ten viable pairs. They also compare the optimizer with an exhaustive search on 500 synthetic relabelings. A noiseless example with six different orbits recovers all six disjoint pairs and the planted inclination of 89.25513388° to better than 0.0000001° when the model allowance is disabled. With the original allowance, all six pairs remain compatible at the true inclination. This confirms numerical recovery under known inputs. It does not assert such precision on the real star.
