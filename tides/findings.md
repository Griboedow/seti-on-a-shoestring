# LHS 1817 • The third wave changes sign, and ordinary spots struggle in the infrared

**The optical prediction failed.** A stable tidal distortion of the M dwarf should give a small negative third cosine in TESS. Its average looked right, but the first of three seasons had the opposite sign. Small, changing dark regions can reproduce all eight measured optical coefficients in each season. The light curve alone gives an ambiguous radius and inclination.

**The sharper constraint comes from 12 simultaneous WISE scans in March 2010.** The variation peaking at conjunction was **5.68% at 4.6 µm and 11.52% at 12 µm**. We allowed different mixtures of eight model atmospheres at every point on a rotating stellar surface. Given at most the observed 4.6 µm cosine, this model permits at most **4.81%** at 12 µm. This is a retrospective, model-dependent limit. It becomes weaker if the radiation pattern varies strongly across the surface. Other natural mechanisms, including emission outside the photosphere, remain open. There is no evidence for technology here.

![Third harmonic across three seasons, conditional radius estimates, predicted and measured W2 modulation and the paired WISE colour test](tides.png)

## Which results were predictions?

The [forecast and numerical model](https://github.com/Griboedow/seti-on-a-shoestring/commit/bd29561) were published before extracting the third and fourth harmonics for this test. [Earlier work](../phase/findings.md) had examined the same light curves, including the optical double wave and the infrared colour change. [Winters et al. (2020)](https://arxiv.org/pdf/2004.11225#page=8) already modelled the MEarth double wave and warned that starspots could affect it. The arbitrary surface maps and simultaneous colour bound below are exploratory follow-ups to a known anomaly.

We used the [spectroscopic clock](../epoch/findings.md) throughout. At phase zero the white dwarf is in front, with no eclipse. C1 is the signed fraction multiplying the cosine with maximum at phase zero. S1 multiplies the sine with maximum at phase 0.25, when the M star approaches us. C2 and S2 describe two oscillations per orbit, and so on. The free semiamplitude of harmonic n is the length of the vector (Cn, Sn).

### The optical test

A synchronous Roche surface with the [Gaia-based inclination of 31.32°](../photocentre/findings.md) and [published 0.29 solar-radius M star](https://arxiv.org/pdf/2607.11320#page=5) predicts C3 = −63 parts per million (ppm). The unequal near and far sides of the distorted star produce this small asymmetry. The three observing seasons give the following signed coefficients, in ppm.

| TESS sectors | C1 | S1 | C2 | S2 | C3 [central 95%] | S3 | C4 | S4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Model | +458 | +3,112 | −3,395 | +1 | −63 | −5 | +6 | 0 |
| 19 and 20 | +12,811 | +3,253 | −4,668 | +119 | +73 [+16, +126] | +102 | +3 | −82 |
| 59 and 60 | −6,616 | +7,486 | −4,519 | −541 | −232 [−295, −175] | −217 | +36 | +56 |
| 73 | −5,603 | +4,678 | −5,281 | +181 | −20 [−110, +70] | −253 | +25 | +36 |

The equal-season C3 is −60 ppm. Only one season has a negative upper resampling limit, and only one has |S3| ≤ |C3|. Simple aperture photometry gives C3 of +82, −235 and +12 ppm. Changing the detrending interval, flare cut or harmonic order preserves the first two seasons' opposite signs. The model C4 of 6 ppm is smaller than the uncertainty in a single season. The intervals include block and shared clock resampling. They do not model persistent activity.

[Decision](decision.csv) · [Sectors](sectors.csv) · [Seasons and alternative reductions](seasons.csv) · [Injection check](response.csv)

### Can the double wave still be tidal?

Yes, in part. Its maxima lie near the expected phases 0.25 and 0.75. Assigning the entire mean C2 to the model at fixed inclination requires a radius of **0.325 solar radii**. The three seasons separately require 0.321, 0.318 and 0.334. The published projected line width of 27.9 ± 1.3 km/s gives **0.329 ± 0.015** at that inclination if rotation is aligned and synchronous and all broadening attributed to rotation is correct. The error here carries only the quoted width uncertainty. At 0.29 solar radii the expected projected speed is 24.6 km/s.

This apparent agreement depends on the assumptions. At fixed luminosity, 0.325 solar radii would imply about 3,030 K, below the published 3,220 K. Changing the temperature exponent for gravity darkening from 0.05 to 0.11 shifts the conditional radius from 0.337 to 0.314. Even at 0.29 solar radii, unrestricted 2,800 K patches covering **1.0–1.5% of the entire surface** can reproduce the eight coefficients of each season if the map changes between seasons. These are minimum areas within a flexible model. They do not reconstruct individual spots. A unique dynamical mass does not follow from the photometry.

[Radius and line width](radius.csv) · [Surface constraints](spot_bounds.csv) · [Temperature contrasts](spot_colours.csv)

### How much light do the two stars exchange?

Complete absorption and immediate local reradiation raise the hottest illuminated point by at most **0.55 K on the M dwarf and 1.97 K on the white dwarf** in the reference calculation. The two stars present their heated faces half a cycle apart. The M dwarf dominates the unresolved modulation.

| Predicted component, ppm | TESS | WISE W2 |
|---|---:|---:|
| C1 from the tidal shape and surface gravity | +332 | +83 |
| C1 from heating the M star | +131 | +44 |
| C1 from heating the white dwarf | −4.8 | −0.2 |
| S1 from Doppler beaming, leading term | +3,106 | +412 |
| Combined C2 | −3,395 | −2,422 |

The full stellar model gives a W2 first semiamplitude of 0.043% before sampling. The actual March and September scan times mix some double-wave power into the first harmonic. Fitting just one sinusoid then gives **0.031% and 0.064%** for the model versus **5.80% and 5.63%** observed. The measured peaks fall 0.027 and 0.002 cycles before conjunction. Allowing a second harmonic still gives 5.87% and 5.56%. The March C2 is −2.32 ± 0.60%, but September gives −0.45 ± 0.66%. One short visit cannot establish a recurring tidal signal at the larger amplitude.

Across 300 later W2 scans in 21 seasons, the equal-season C2 is **−0.477%** with a central 95% resampling range **−0.731% to −0.230%**. The estimates for two comparison stars are +0.089% and +0.250%. The target interval admits both the nominal tide and the −0.346% predicted by adopting the larger optical radius. The later C1 of +0.589% is still larger than the model +0.013%. There is no temporal overlap between these WISE visits and the five TESS sectors.

[2010 scans and models](cryo.csv) · [Later visits](neo.csv) · [Season resampling](later.csv) · [Full model grid](models_orbit.csv)

## Can surface temperature patterns explain the WISE colour?

For W2 alone a flexible map of 2,600–3,000 K patches on the M star can reproduce the measured March and September first harmonics. It requires at least **10.5% and 10.0%** of the whole surface, respectively, in the nominal geometry. In this model, the optical component aligned with the W2 maximum would have reached at least 9.9% and 9.2% in the TESS band at those times. The [nearby MEarth measurements](../redlight/findings.md) show much less optical variation, but their nearest dates are eight days later and the filters differ.

The simultaneous test avoids that timing problem. For March we retained only frames with accepted W2 and W3 measurements, averaged duplicate frames in a scan, and gave the 12 scans equal weight in both bands. This differs from the inverse-variance fits on all available W2 scans above. The observed **difference between signed C1 values is +5.85 percentage points**. The central 95% range from paired scan and clock resampling is +4.34 to +7.47 points. The ranges describe sampling scatter for a previously selected target. They exclude neither calibration errors nor errors in stellar atmospheres.

At each surface element we allowed any mixture of stellar spectra between 2,600 and 3,600 K on the adopted grid, including hot regions, with no requirement to preserve luminosity. A [linear inequality](methods.md#bounding-the-march-colour) bounds the difference for **every** such map if C1 in W2 is nonnegative. It also bounds W3 separately if an upper limit on W2 is specified.

| Assumptions | Maximum W3 C1 for W2 C1 ≤ 5.68% | Upper bound on W3 minus W2 C1 for any nonnegative W2 C1 |
|---|---:|---:|
| Nominal temperature grid and limb laws | 4.81% | 0.40 points |
| Cooler regions only | 4.68% | 0.34 points |
| Wider grid, 2,400–3,800 K | 5.18% | 0.59 points |
| Wider grid, strong temperature dependence of W3 limb emission, constant extra W2 light of 10% | 9.07% | 4.10 points |

The bounds apply to a fixed map corotating over the 1.12-day visit. Removing each scan in turn leaves the nominal W3 bound **6.42–7.13 percentage points below** the measured W3 cosine. Dividing by the median of normalized comparison stars in each scan leaves a 7.27-point gap. A fainter control shows a large difference of the opposite sign (−8.45 points), a warning against treating the five controls as a precise false-alarm distribution. The comparison closest in brightness gives +1.02 points.

**Where the inference breaks.** We lack measured angle-dependent W3 intensities for each temperature. If each surface element can independently switch from limb brightening to limb darkening across a deliberately wide range of linear coefficients, −0.25 to +0.45, an optimizer can match both measured cosines. This is a mathematical counterexample with unconstrained angular emission. It has not been shown to describe an M dwarf or to fit the complete light curves. More decisive observations would measure the optical and mid-infrared variability during the same bright state, ideally with phase-resolved spectra and polarimetry to separate thermal and magnetic emission.

[Paired fluxes](paired_scans.csv) · [Colour estimates](paired.csv) · [Controls](field.csv) · [Map limits](limits.csv) · [Inequality checks](certificate.csv) · [Free limb laws](free_limb.csv)

## Reproduction

Run **python reproduce.py** in this directory in a checkout with NumPy, SciPy, pandas, Astropy, requests and Matplotlib. The script reuses any matching local archives and otherwise downloads about 410 MB, sequentially. The [methods, input provenance and tests](methods.md) describe what can be checked directly from the published tables.
