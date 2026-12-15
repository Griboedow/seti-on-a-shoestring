# Does an exoplanet resume its old transit schedule after a sudden delay?

**No repeat survived the timing checks.** Kepler-1312 b showed the strongest pair of delays in the main search. Three transits arrived about 12 minutes late in the early observations and another three about 14 minutes late in the later observations. In 321 of 1,999 searches with randomized timing phases, the strongest repeat was at least as large. When we timed the same transits directly from the light curves, the later delay fell to less than a minute in both standard flux products.

![Timing of Kepler-1312 b, a comparison with randomized searches and the recovery of simulated delays](clock_check.png)

## Why look for a return to the old schedule?

A transiting object that deliberately changed its apparent crossing time and then resumed an old schedule could leave a short plateau in the difference between observed and predicted times. One interval between transits would lengthen, the next few would be ordinary, and one would shorten by nearly the same amount. This requires recovery of **both the original phase and the period**. For Kepler-1312 b, a 12-minute shift in one orbit would change the apparent interval by about 0.15%.

Planetary perturbations near a mean-motion resonance often produce [slow, roughly sinusoidal variations](https://arxiv.org/abs/1207.4192). A short plateau with abrupt edges and quiet observations on either side is harder for a smooth oscillation to mimic. [Conjunctions](https://arxiv.org/abs/1411.0004), spot crossings, an overlapping transit, sampling and ordinary measurement errors can still move a fitted midpoint. A timing shift alone cannot establish a change in orbital motion, much less identify its cause.

## Selection and validation

The [design record](design.md) preceded inspection of the timing scores. It was an internal plan without external preregistration. The analysis used [Holczer et al. (2016)](https://doi.org/10.3847/0067-0049/225/1/9), [VizieR tables 2, 3, 5 and 8](https://doi.org/10.26093/cds/vizier.22250009), and the [NASA cumulative Kepler Objects of Interest catalog](https://exoplanetarchive.ipac.caltech.edu/docs/PurposeOfKOITable.html). We matched Kepler Object of Interest (KOI) numbers and checked Kepler Input Catalog identifiers.

| Population | Objects | Stars | Early times | Late times | Early windows | Late windows |
|---|---:|---:|---:|---:|---:|---:|
| Confirmed planets with median single-transit S/N at least 10 | 168 | 167 | 21,467 | 21,196 | 12,003 | 11,326 |

The input contained 295,187 times for 2,599 KOIs. The [full ranking](ranked.csv) also includes 24 candidates and 12 catalog false positives above the same signal-to-noise cut, plus 611 objects below it. Those groups were kept separate from the primary test. Window counts include overlapping trials.

1. We split at predicted BJD 2,455,690. Both halves needed at least 45 usable measurements and one complete test window. We excluded catalog overlaps, missing or nonpositive errors and errors over twice the early median. The uncertainty floor was the larger of 80% of that median and 1.4826 times the median absolute deviation of adjacent early timing differences divided by √2. Estimating the floor required ten such differences. The main search kept timing outliers and recorded their flags.
2. Each test covered 23 consecutive orbital slots. The three central transits and both immediate neighbors had to be present, with six or more measured times in each ten-slot wing. We fitted straight lines to each wing and to both jointly by inverse-variance weighting. The joint fit could cost at most 2.30 in additional χ² relative to two separate lines. Joint reduced χ² had to be at most two and both adjacent points had to fall within two assigned errors of the joint line.
3. All three central residuals had to share a sign, with χ² at most 4.61 about their weighted mean. The score was the absolute mean offset divided by its propagated error, including the covariance of the fitted line. Failed windows scored zero. The same selection was applied to simulated clocks. The score is a ranking statistic and has no standalone Gaussian significance.
4. We ranked planets by the strongest early event of either sign. Among the top ten, we searched later times for the strongest event at the same planet in the **same direction**. Its date and amplitude were free. The test statistic was the largest of the ten smaller early/late scores. We also tracked the strongest single event and the exploratory maximum over all planets.

The catalog ephemeris and transit templates used data from the whole mission. Adding any linear ephemeris to a series leaves our local score unchanged, which we test in [checks.py](checks.py). Eligibility uses coverage on both sides of the split. Early and late intervals are disjoint, but they share the telescope, stellar variability, catalog processing and the early error floor.

## What the apparent repeats looked like

**Kepler-304 b** led the early ranking with a −12.79 minute shift and score 3.93. Its best same-direction late score was 0.45. Seven of the ten strongest early events contained a catalog timing flag in the central triplet.

**[Kepler-1312 b](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1312)**, KIC 5794570, ranked fourth early. The following windows produced the largest repeated score, 3.674, in both the top-ten test and the exploratory all-planet search. Offsets are weighted means after subtracting the joint wing prediction. The errors in the first row are the adopted formal errors of the means.

| Timing estimate | Early, transits 24–26 | Late, transits 157–159 |
|---|---:|---:|
| Published times | +11.60 ± 3.16 min | +14.21 ± 3.27 min |
| Simple aperture flux (SAP), own fit | +7.36 min | +0.31 min |
| Corrected aperture flux (PDC), own fit | +8.13 min | +0.02 min |
| SAP, allowing for planet c | +6.18 min | −1.51 min |
| PDC, allowing for planet c | +6.79 min | −1.55 min |

Transit 158 already carried a nonzero timing flag. Requiring all three central points to be unflagged left 20,297 windows across the primary sample. The best late score for this planet fell from 4.34 to 1.43. **Kepler-762 b** then led the [unflagged search](flags.csv) with 3.05. Its early window lost required coverage under our photometry cuts, and the later window failed the quiet-wing and return tests.

The [other confirmed planet in the system](hosts.csv), Kepler-1312 c, has a period of about 1.116 days. Its cumulative KOI ephemeris predicts transit centers about 55 and 61 minutes after b at transits 24 and 159. We tested the effect by removing its expected integrated transit deficit, using the catalog depth of 109 ppm, duration of 1.32 hours and an assumed fractional ingress of 0.15. This changes the mean offsets by roughly one to two minutes. It cannot account for the full discrepancy.

## How often did ordinary controls do as well?

Each row summarizes 1,999 complete top-ten searches. The last column is (exceedances + 1) / 2,000. These frequencies depend on the particular controls and do not estimate the probability of technology.

| Control | Searches scoring at least 3.674 | Adjusted fraction |
|---|---:|---:|
| Randomized Fourier phases with observed standardized residuals | 321 | 0.1610 |
| Near-resonant sinusoid and synodic oscillation plus noise | 206 | 0.1035 |
| Sampling harmonics and seasonal offset plus noise | 1,920 | 0.9605 |
| Real later series reassigned within coverage groups | 187 | 0.0940 |

- **Correlated timing control.** In each half we removed a fitted line and divided by assigned errors. We linearly interpolated missing orbital slots, randomized the phases of the Fourier coefficients and kept only observed slots. Rank remapping restored the exact distribution of observed standardized deviations. Multiplication by the original errors restored the uncertainty pattern. Interpolation and rank remapping alter the spectrum. Among all checked series marked for long-term variability, the median lag-one correlation was 0.402 in the data and 0.427 in the simulations. [Lag diagnostics](lag_check.csv) include the candidate cohort and lags of 1, 3 and 10 orbits. This model does not preserve exact large gaps, phase coupling or correlations across stars in the underlying process. The times of missing measurements are preserved.
- **Orbital control.** We drew a modulation period log-uniformly from 25 to 125 inner orbits and a neighboring period ratio on either side of 2:1 or 3:2 consistent with that period. We added a long sinusoid of amplitude five median timing errors and a synodic term of amplitude 0.7, with random phases and independent Gaussian measurement errors. These are illustrative stress tests for a restricted family of interactions. We did not fit individual masses or integrate full planetary systems. Among the 13 primary planets listed with long-term variations, the largest measured repeat was 2.57. Among the four appearing in the near-resonance table it was 1.84.
- **Sampling control.** We imposed signals at the [Kepler long cadence](https://archive.stsci.edu/kepler/manuals/archive_manual.pdf) of 29.4244 minutes and its first harmonic, with amplitudes of 1.5 and 0.6 median errors, plus a repeating four-season offset of amplitude one median error on a 372.5-day cycle. The chosen amplitudes intentionally stress the search. They are not measured instrument parameters. Both synthetic stress tests share their phases across the split.
- **Real-host control.** A separate permutation reassigned intact late series among planets grouped by their number of testable late windows, in groups of about 12. This preserves the observed late timing patterns and asks how much the identity of the planet matters. Exchangeability within each group is approximate.

The [full results](controls.csv) and [individual control trials](trials.csv.gz) also show how often a single impressive excursion occurs. The early leader was surpassed or matched by 1,949 of 1,999 randomized-phase searches. In the separate candidate cohort, KOI-1546.01 led with a repeat of 3.85. It is still listed as a [candidate at NASA](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-1546), while [Santerne et al., Table 1](https://www.aanda.org/articles/aa/pdf/2016/03/aa27329-15.pdf#page=23) classify it as a contaminating eclipsing binary. At low signal-to-noise, Kepler-1446 b gave large apparent shifts. Several fits reached the timing grid edge, and the repeat failed when the grid was widened.

## Rechecking the photons

We read [81 Kepler light curves](lightcurves.csv) from [MAST](https://archive.stsci.edu/missions-and-data/kepler), covering the five systems discussed above. Of 269,716 usable observations, 65,227 lay within 2.1 catalog transit durations of a predicted midpoint. We required finite time and flux in both products and zero SAP quality flags. For each flux product we fitted a symmetric trapezoid integrated over one exposure, excluding both entire 23-slot test windows when estimating its shape. A separate local constant and slope were fitted at each trial midpoint. The comparison keeps catalog timing weights fixed to expose changes in the midpoint estimates. The [new times](retimed.csv) and [window fits](rechecked.csv) reuse the original photons.

At transit 158 of Kepler-1312 b the listed residual is +19.3 minutes. The simple linear-baseline fits without planet c gave −13.8 minutes in SAP and −19.8 in PDC. Among [239 measurable epochs](all_1312b.csv), five SAP and eight PDC discrepancies were at least that large, including this event. The standard quality cut removed [three finite measurements near this transit](quality.csv), two with flag 8192 and one with flag 128. The [Kepler Archive Manual, Table 2-3](https://archive.stsci.edu/kepler/manuals/archive_manual.pdf#page=19) identifies these as collateral and aperture cosmic-ray flags. These flags alone do not establish the cause.

We tested 24 combinations of two flux products, three baseline polynomial degrees, keeping or restoring the two cosmic-ray flag types, and including or omitting the correction for planet c. The best smaller score across the two original windows was only 1.72 in the [sensitivity analysis](sensitivity.csv). These are correlated remeasurements. The old catalog template, our simplified shape, quality selection, stellar activity and local baselines can all affect timing. No unique cause was identified.

## What could the search miss?

At each amplitude we injected 100 pairs of three-transit shifts into the measured times of each confirmed planet, one at a random eligible window per half and both in the same randomly chosen direction. We held the sample, error floor and other planets fixed. Success required identifying the injected early window as the planet's strongest, entering the top ten, and scoring at least 3.978 at both exact windows in the injected direction. This is the 95th percentile of the randomized-phase top-ten statistic.

| Shift per transit, in median early timing errors | Median absolute shift | Pairs recovered / 16,800 |
|---|---:|---:|
| 2 | 8 min | 124 (0.74%) |
| 3 | 12 min | 1,819 (10.83%) |
| 4 | 16 min | 2,791 (16.61%) |
| 8 | 32 min | 2,847 (16.95%) |

The strict requirements on the wings and the agreement of the three middle times reject many real noise patterns regardless of the added signal. The [low recovery ceiling](recovery.csv) limits the result to this narrow pattern in well-sampled data. Injections into extracted times cannot test loss of information in the photometry pipeline. No population limit follows from this exercise.

## Reproduction

Use the [repository environment](../requirements.txt) and run from this directory. The input archives are excluded from Git. The first command retrieves the three timing tables and reuses the neighboring transit study's KOI and ephemeris files if present. Otherwise it fetches those two files into the local scratch directory using the shared [source manifest](../transits/manifest.json). The FITS step transfers approximately 35 MB and caches the files locally.

~~~sh
python sources.py
python search.py
python controls.py
python injections.py
python retrieve.py
python remeasure.py
python robustness.py
python audit.py
python figure.py
python checks.py
~~~

[Query URLs and hashes](sources.json), [FITS URLs and hashes](lightcurves.csv) and the [planet table query](hosts.url.txt) identify the source data. The host overview is an auxiliary snapshot that can be refreshed directly from its query URL. VizieR timestamps in the response headers can change the raw hash even when all numeric rows agree. The NASA catalog is live. Exact regression checks assume the recorded snapshot. The random seed is 872301 with fixed offsets for control families. In [ranked.csv](ranked.csv), prefixes a and b denote the early and late events, times are BJD minus 2,454,900, offsets are minutes and slopes are minutes per orbit.
