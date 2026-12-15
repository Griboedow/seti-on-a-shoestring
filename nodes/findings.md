# When do two transiting planets actually line up?

**An accurate transit clock can still miss a beam between planets.** For Kepler-11 d → c, replacing linear clocks with measured early transit times retains 99.4% of the response to a hypothetical unit beam. A published six-planet orbital solution, checked against those same clocks, retains just **26.9%**. Eleven of the original 20 observing windows have no direct overlap. Different orbital solutions give different answers.

This is a geometry audit of the [ten fixed directions](../relay/predictions.csv) from the [four-time Kepler experiment](../relay/protocol.md). We used the original early cadence mask and no off-transit brightness statistic. We did not open Q9–17 time series or individual later transit measurements. Published orbital summaries can incorporate the entire mission. Nothing here changes the prediction list, tests a new light curve or establishes the presence of a transmitter.

![Fractions of simulated orbits retaining the four-time signal, results for four different dynamical systems, sensitivity to source eccentricity and response per Kepler-11 episode](geometry.png)

## What survives a change in geometry?

The original test assumed circular orbits with the same orientation on the sky. A hypothetical source A directs a broad beam at B. We see leakage just outside B's silhouette if B is in front, the projected separation lies inside a 2° half-angle and both planets clear the star. We calculate how much a beam following **different orbits** would contribute in exactly the original exposures and their shifted controls.

The response R is the weighted four-time contrast divided by that for the original beam. R = 1 reproduces the reference, R = 0 leaves no net contrast. It can exceed 1 or turn negative when the control exposures change. An episode's **direct** response uses the unshifted exposures alone. Neither quantity measures flux or detection significance.

The next table gives the fraction of orientation trials with R ≥ 0.5. The first column of fractions integrates an unconstrained relative node uniformly over a full turn at the catalogue impact parameters. The next two use an approximately coplanar population with a 1.5° mutual inclination scale, allowing uncertain transit chords and either hemisphere. Both planets must transit. The eccentric scenario adds independent eccentricities with Rayleigh scale 0.02 and random pericentre angles. The last two columns are separate interventions on the original geometry.

| Direction | Episodes | Uniform node | Circular, 1.5° | Eccentric, 1.5° | R from early clocks alone | Source e cos ω at first R < 0.5 |
|---|---:|---:|---:|---:|---:|---:|
| Kepler-11 d → c | 20 | 2.7% | 97.4% | 25.5% | 0.994 | −0.009 / +0.009 |
| Kepler-20 b → c | 42 | 2.9% | 99.1% | 84.8% | 0.994 | −0.036 / +0.033 |
| Kepler-82 d → e | 72 | 1.9% | 88.6% | 71.9% | 0.851 | −0.043 / +0.044 |
| Kepler-306 d → b | 21 | 3.6% | 99.7% | 33.0% | 0.907 | −0.006 / +0.007 |
| Kepler-1464 b → c | 20 | 4.4% | 99.9% | 18.6% | 0.980 | −0.005 / +0.006 |
| Kepler-191 b → c | 24 | 1.6% | 95.8% | 60.8% | 0.887 | −0.014 / +0.013 |
| Kepler-370 c → b | 33 | 4.1% | 96.1% | 22.2% | 0.984 | −0.007 / +0.007 |
| Kepler-305 d → e | 24 | 3.9% | 95.2% | 23.3% | 0.934 | −0.007 / +0.008 |
| Kepler-334 b → c | 44 | 3.3% | 90.9% | 70.6% | 0.965 | −0.030 / +0.031 |
| Kepler-27 d → c | 22 | 4.1% | 100.0% | 96.1% | 0.976 | −0.060 / +0.063 |

The [machine-readable summary](summary.csv) includes each direction's nominal control cancellation. **These fractions depend strongly on the assumed population.** The ten-pair mean goes from 3.25% under unrestricted nodes to 97.7%, 96.3% and 86.1% for circular orbits at scales 0.5°, 1.5° and 3°. Adding small eccentricities at 1.5° gives 50.7%. A displayed 100% only means all simulated cases passed. The model omits information from additional transiting planets and correlations between fitted elements. It gives no posterior odds for any individual system.

We used 567 accepted [Holczer et al. transit measurements](https://doi.org/10.3847/0067-0049/225/1/9) for 15 of 20 planets. Only five pairs have times on both sides. For a missing planet we kept the catalogue clock. Under the 1.5° circular model, moving those clocks together with the uncertain geometry reduces the mean from 96.3% to 95.4%. Correcting light travel across the orbits alone changes each nominal R by less than 0.004. See [timing coverage](timing_coverage.csv), [node integrals](node_integrals.csv), [scenarios](scenarios.csv) and [individual episodes](windows.csv).

## Four published systems in three dimensions

We integrated every body in the relevant adopted [Judkovsky, Ofir & Aharonson (2024) Table 6](https://doi.org/10.3847/1538-3881/ad16e2) states. **An epoch ambiguity matters.** The table stores integer days. Using them literally displaces the 250 measured early transits by about half a day and gives zero response in all four systems. After seeing that offset we tried restoring the fractional day of each star's first archived cadence. Median absolute timing differences fell from 736–777 minutes to 4.7–15.4 minutes across systems. This is a working interpretation of the timestamps. The original cause remains uncertain. Using the source planet's observed median offset for both planets gives the same four above/below-half outcomes, as does simply adding 0.5 day. See the [clock checks](epoch_checks.csv).

| Direction | Mutual tilt | R after epoch check | R retimed to early transits | R if nodes aligned | Direct ≥ half | Direct zero |
|---|---:|---:|---:|---:|---:|---:|
| Kepler-11 d → c | 6.93° | 0.269 | 0.272 | 0.604 | 7/20 | 11/20 |
| Kepler-191 b → c | 12.41° | 0.099 | 0.072 | 0.134 | 4/24 | 20/24 |
| Kepler-334 b → c | 3.55° | 0.779 | 0.756 | 0.936 | 40/44 | 2/44 |
| Kepler-27 d → c | 10.17° | 0.073 | 0.055 | 0.368 | 3/22 | 12/22 |

In Kepler-11, **episodes 13–18 in Q6 and Q7 carry 48.4% of the reference weight**. All six miss entirely in the integrated model, including after correction to measured transit times. The loss is concentrated in a few important conjunctions. [Episode dates and responses](dynamical_windows.csv) make this prediction independently checkable. Aligning the nodes rotates the receiver in the sky plane without changing its transit times. It is an artificial diagnostic.

The inferred tilts are uncertain. A randomly oriented observer would see all six Kepler-11 orbits transit in about 0.0245% of directions for these instantaneous ellipses, versus 0.990% with the nodes forced together while preserving our transit inclinations. This [viewing-area calculation](viewing.csv) illustrates a selection effect. Multiplying it into a fit already conditioned on observed transits would double-count geometry. The authors also explicitly question the Kepler-27 solution, including the fairly eccentric inner orbit and possible unseen companions. We used KOI-841.03 for the source labelled Kepler-27 d by the survey. The other six systems had no complete adopted state in this table.

## The two leading directions

**Kepler-11.** Three fits in the same 2024 paper give approximate differences in projected tilt of +1.58°, −7.94° and −6.89°. Applying those tilts and the corresponding changing transit chords to circular tracks gives R = 0.790, 0.345 and 0.370. An independent check using three early [Migaszewski et al. (2012) solutions](https://arxiv.org/abs/1205.0822) gives 0.172, 0.342 and 0.568 after aligning clocks. Their epochs and timing errors warrant caution, detailed in the [methods](method.md). The [Lissauer et al. (2013)](https://arxiv.org/abs/1303.0227) orbital shapes at fixed survey clocks with a common node give 0.60–0.66 across sign conventions. Neither the early timings nor observing six transits uniquely fixes this geometry.

**Kepler-20.** [Müller et al. (2022)](https://arxiv.org/abs/2110.09268) explicitly tested mutual orientations with overlapping transits and found little statistical support for a particular arrangement. With a shared node their circular Table 3 values give R = 0.686–0.690 across hemisphere choices. The two central scaled semimajor axes imply stellar densities differing by 15%. Enforcing the survey's shared stellar density while retaining their inclinations and clocks gives 1.006–1.008. The circular version of [Buchhave et al. (2016)](https://arxiv.org/abs/1608.06836) gives 0.997–1.004. Combining their marginal eccentricity-vector components instead gives 0.217–0.280. Those components do not define a joint best fit.

The newer RV analysis by [Bonomo et al. (2023), Table A.1](https://arxiv.org/abs/2304.05773) reports one-sided **68.27%** eccentricity bounds of 0.083 and 0.076. They are neither detections nor hard limits. At their central clocks and inclinations with common nodes, setting both eccentricities to 0.02 preserves at least half the response for all 5,184 sampled pericentre combinations per sign. At both quoted bounds only 14.6–14.9% pass. See [the angle grid](apsides.csv) and [fit comparisons](fit_sensitivity.csv).

## A more useful orbital constraint

For these ten directions the source's **e cos ω** matters much more than the receiver's. Holding the transit time fixed constrains position near inferior conjunction. On the far side of the star the same clock permits a large shift. In the edge-on limit a small change in source e cos ω moves the sky coordinate by about a(1 − cos φ)² times that change, with φ measured from transit. This coefficient reaches 4a halfway around the orbit.

For Kepler-11, a change of 0.01 corresponds to a median displacement of 0.75 beam radii for d and only 0.016 for c in the original direct exposures. The [one-parameter scan](eccentricity_limits.csv) first falls below half response for d at ±0.009 on a grid spaced by 0.001. Kepler-20 b tolerates about four times as much. These are geometric tolerances around the catalogue model. Future searches could use independent constraints on the source eccentricity vector and relative node to weight predicted windows before testing any flux. A failed trial with one geometry leaves many others open.

[Local plan](protocol.md) · [Methods and reproduction](method.md) · [Earlier injection audit](../relay_tests/findings.md)
