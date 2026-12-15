# Does TRAPPIST-1 brighten when one planet lines up behind another?

**No optical enhancement repeated at the predicted geometry.** Before a five-day gap in the K2 observations, the strongest eligible pattern was planet d behind planet c. The weighted excess fell from 4,571 parts per million (ppm) in 12 early windows to 186 ppm in six later windows. The one-sided validation p-value was **0.409**. The largest apparent brightenings in other directions involved a stellar flare and changes spread across almost the entire detector image.

![Early and late alignment scores and two K2 target-pixel checks](alignment_check.png)

## What could be visible from Earth?

Suppose a transmitter associated with a more distant planet directs light toward a nearer planet. Earth might receive a little of the beam outside the receiving planet's limb. Exact alignment can **hide** the transmitter behind the receiver. This gives a distinctive prediction. For a uniform beam with half-angle θ, projected separation ρ, line-of-sight separation Δz and receiver radius R, the simplified visibility rule is

```text
receiver closer to Earth than source
R < ρ ≤ Δz tan(θ)
```

The test assumes a visible emitter at the projected center of the rear planet and a beam tracking the receiver. It treats each direction separately. For example, d → c is only visible with c in front. The geometric overlap of two planetary disks is a different condition, ρ below the sum of their radii. Light from a centered transmitter can clear the receiver during a partial overlap. We also tested ordinary disk overlap and the blocked central region.

This builds on the [planet–planet occultation calculations of Luger et al.](https://arxiv.org/abs/1711.05739) and the [Allen Telescope Array search of Tusay et al.](https://arxiv.org/abs/2409.08313). The present test uses optical brightness at precomputed times, explicitly excludes the receiver's shadow from the main test and checks whether the selected direction repeats later. No transmission from TRAPPIST-1 is assumed to exist.

## The prediction and the held-out observations

K2 Campaign 12 recorded 115,860 nominal 58.85-second cadences from 15 December 2016 to 4 March 2017. We used the gap from 1 to 6 February to split the observations. These are separate intervals in one campaign, with the same telescope and field. A full seasonal replication is unavailable.

The [local protocol](protocol.md) was written after examining the metadata, timing solution, total noise and spacecraft gap, before computing the alignment-weighted brightness. Seven of the 42 directions met the coverage rule. The other directions are included in [scores.csv](scores.csv), with their eligibility marked. Each score is in standard deviations of the shifted-light-curve control distribution. The distributions have strong tails, so empirical p-values are used throughout.

| Rear → front | Early windows | Early score | Later windows | Later score | Later p |
|---|---:|---:|---:|---:|---:|
| d → c | 12 | +2.42 | 6 | +0.06 | 0.409 |
| c → d | 11 | +1.66 | 6 | −2.16 | 0.989 |
| e → c | 9 | −0.16 | 5 | −0.74 | 0.773 |
| c → b | 21 | −0.21 | 10 | +0.75 | 0.216 |
| b → d | 13 | −0.60 | 5 | −0.63 | 0.727 |
| b → c | 15 | −1.33 | 10 | +2.37 | 0.030 |
| e → b | 7 | −1.52 | 10 | −0.49 | 0.685 |

The early d → c score had p = 0.0257 for that link alone and p = 0.1055 after taking the maximum over eligible links. We fixed this direction for the sole validation test. The most favorable later direction, b → c, had a negative early score and a later maximum-adjusted p of 0.1244. It was not the selected prediction.

Three additional searches tested alternative ways of selecting a pair.

- Maximizing the **weaker of the two scores** across seven eligible directions gave d → c, with [global p = 0.797](joint.csv). Both halves were randomized and the selection repeated.
- Allowing [all 42 directions](all_directions.csv), including sparsely sampled ones, favored d → b with global p = 0.168. Its early high score was driven by a diffuse change in the image.
- Pooling the two directions of each pair before scoring tests a symmetric link with equal apparent brightness. Twelve unordered pairs met the resulting coverage requirement. The strongest was [b–d, global p = 0.432](two_way.csv).

## What the pixels showed

The standard aperture used all 121 pixels of the 11 × 11 target image. We independently summed a 5 × 5 box around the star and subtracted 25 times the median of the 72 outermost pixels. These measurements share exposures. They test where the extra light fell. The dates below are barycentric Julian dates (BJD) minus 2,450,000.

| Link and interval | Start | Pipeline excess | Compact aperture excess | Diagnostic |
|---|---:|---:|---:|---|
| d → c, early | 7752.8867 | +3.79% | +4.33% | One short brightening dominates the early excess |
| d → b, early | 7785.2157 | +44.65% | −0.12% | 118 of 121 pixels brightened |
| d → e, later | 7794.0884 | +26.00% | −0.13% | 116 of 121 pixels brightened |
| b → c, later | 7812.9788 | +8.87% | +7.78% | A large flare peaked 40.2 minutes before the window |

These are weighted means of the uncapped excess within selected windows. The [pixel diagnostics](pixel_checks.csv) compare high-weight frames with an earlier local reference. Two very bright plateaus vanished after local sky subtraction. This supports a diffuse or instrumental origin and does not identify a particular cause. The b → c event was the decaying tail of a multi-peaked flare reaching about four times the baseline **in excess light** before the alignment began.

The early d → c brightening is more interesting. Its peak was inside the window and remained visible in the compact aperture. The [event table](event_checks.csv) shows that the whole interval falls within a flare-like excursion. The data do not establish its cause. Excluding such excursions changed the compact-aperture early d → c score from +1.16 to −1.37. The later compact score stayed below +0.82. The primary search retained bright events because an aggressive flare cut could remove a genuine short signal.

A separate [timing control](flare_rates.csv) asked whether the [36 bright-event peaks](flare_peaks.csv) preferentially occurred during modeled alignments. We cyclically shifted peaks among valid samples within each observing day, preserving the number per day. The maximum visibility weight across directions summed to 4.54 at the real peaks, versus 3.08 expected (p = 0.148). For d → c alone the nominal p was 0.0264 and the maximum-adjusted p was 0.679. Frequent stellar activity is a documented source of false matches in this field, as reported by [Vida et al.](https://arxiv.org/abs/1703.10130).

## Geometry, uncertainty and noise

1. **Orbits.** We integrated the star and seven planets from the maximum-likelihood Jacobi elements of [Agol et al.](https://arxiv.org/abs/2010.01074), using the epoch and conventions in their [published dynamical model](https://github.com/ericagol/TRAPPIST1_Spitzer/tree/0a417ab77425a016eed2b492efa8a556631ac152). The code uses Newtonian point masses and the DOP853 integrator. Across [124 comparable transit centers](transit_check.csv), the median absolute discrepancy from published dynamical predictions was 0.83 seconds and the 95th percentile was 8.71 seconds. The median discrepancy from measured times was 38 seconds. These comparisons validate the implementation. The published solution used transit observations including K2.
2. **Positive control.** The compact aperture showed a dip at 101 of 107 ordinary stellar transits with sufficient coverage, with a positive median depth for each of the seven planets. The [transit check](transit_recovery.csv) compares fully in-transit samples with shoulders 58–98 minutes away. It does not fit limb darkening or transit depths precisely.
3. **Viewing angles.** At every cadence we averaged 192 scenarios drawn using the published joint chain for impact parameters, stellar density and radius ratios. The default assigns all impact parameters the same sign and uses independent 0.10° Gaussian node scatter. We projected the interacting planar orbits onto these planes. We perturbed transit timing by the published per-planet median uncertainty and applied first-order changes in the eccentricity vectors at fixed transit phase using the marginal errors in Agol et al. The code includes differential light travel referenced to each planet's transit and samples phase within an exposure. These scenarios approximate uncertainties. They do not propagate full dynamical covariances, orbital precession out of the plane or the geometry of an off-center transmitter.
4. **Coverage.** We used a 0.50° beam half-angle and masked every cadence with any planet's projected horizontal distance from the star below 1.35 stellar radii, including secondary eclipses. After quality flags, finite samples and baseline coverage cuts, 88,408 measurements remained. The model gave 136.6 weighted hours summed across directed links, including simultaneous opportunities, and 12.1 weighted hours of disk overlap. The [geometric windows](windows.csv) group samples with at least 10% visibility, merging pieces separated by at most 90 cadences. The window counts in the search apply the photometric masks too. Scores use all weights, including those below 10%.
5. **Photometry and null.** We divided the pipeline-corrected flux by its centered 181-sample rolling median and subtracted one. We capped residuals at ±4.5 times the robust scatter (15,285 ppm per cadence) and removed the mean within each approximately day-long block. The statistic is the sum of visibility-weighted residuals divided by the square root of the sum of squared weights on valid samples. Each direction needed at least 20 squared-weight cadences and five blocks contributing at least one such cadence each, in both intervals. We used 19,999 random circular shifts of the light curve and availability mask together, with the same shift for all directions within each block. This preserves substantial correlated noise but assumes exchangeability within a block and wraps block ends. It does not model stellar flare physics.
6. **Stress tests.** The [secondary checks](diagnostics.csv) used 4,999 shifts per test. The later d → c score was +0.18 at 0.25°, −0.36 at 1°, near zero with wider node scatter or randomized impact signs, +0.50 for geometric disk overlap, and −0.13 after removing orbital harmonics and roll terms. Several narrow or blocked geometries have inadequate coverage. Other controls use simple aperture flux, background, centroid, [time offsets](time_controls.csv) and local sky pixels. The secondary bright-event veto requires a compact-aperture excursion above five scatter units with an adjacent point above two. It removes eight samples before and 92 after the trigger.

## What could this experiment have seen?

We [injected](injections.csv) extra light into the measured flux before the rolling baseline and clipping. Each scenario assumes the link is on at every geometrically visible opportunity. We used 12 separately drawn geometries for each of the seven eligible directions. Recovery requires selecting the true direction early and passing the later one-sided 5% test. The [recovery table](recovery.csv) counts repeated scenarios on the same observations.

| Additional light relative to the aperture baseline | Fixed original null | Null recomputed after injection |
|---|---:|---:|
| 0.1% | 0 / 84 | — |
| 0.3% | 0 / 84 | — |
| 1% | 28 / 84 | 26 / 84 |
| 3% | 81 / 84 | 80 / 84 |
| 10% | 84 / 84 | — |

The more expensive recalibration repeated 1,999 shifts in each half. These are post-pipeline injections. They omit any attenuation by the spacecraft's photometric processing. The results constrain only a bright, persistent and geometrically broad pattern in this specific test.

For scale, imagine 700 nm photons, a uniform cone of half-angle 0.5°, [40 light-years](https://science.nasa.gov/exoplanets/trappist1/) to the system and an ideal [0.95 m Kepler aperture](https://archive.stsci.edu/kepler/manuals/archive_manual.htm) recording one electron per incident photon. Three percent of the roughly 6,000-electron-per-second baseline corresponds to about **2.5 × 10¹⁵ W** emitted into that cone. This is an optimistic illustration. Actual throughput, wavelength, aperture contamination, directionality and duty cycle change the estimate.

There is also a geometric blind spot. The [minimum apparent receiver radii](receiver_sizes.csv), estimated at maximum separation during the campaign, range from 0.017° to 0.100°. An extremely narrow center-directed beam could be completely intercepted. A surface relay, orbital relay, beam aimed away from the receiver's center or intermittent emitter would have different visibility. None is ruled out.

## Reproduction

Run `python replay.py` from this directory. The full analysis downloads 210.2 MB from the [MAST K2 archive](https://archive.stsci.edu/k2/trappist1/) via its public S3 mirror and from the [published model data](https://github.com/ericagol/TRAPPIST1_Spitzer/tree/0a417ab77425a016eed2b492efa8a556631ac152/data). The [file manifest](sources.json) records URLs and SHA-256 checksums. The scripts use directly published photometry and orbital inputs. Large products and temporary files remain in the ignored `cache/` directory.

For a 15.4 MB run, use `python replay.py --core`. This still runs the orbital integration, primary and two-way tests, injections and numerical checks. It skips pixel checks, flare timing, additional diagnostic tables and the figure. The reference environment used Python 3.14.3, NumPy 2.4.4, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3, requests 2.32.5 and Matplotlib 3.11.2. The [checks](checks.py) cover energy conservation, transit times, directional symmetry, masks, direct versus FFT shifts, data splitting, selection and recovery. Results may differ slightly across numerical libraries.
