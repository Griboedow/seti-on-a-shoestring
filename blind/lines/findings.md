# An ordinary transit can mimic extra light

**HD 189733 b · ESPRESSO reanalysis · 27 December 2026**

If a smooth light source replaced some of the starlight lost during a transit, it would make many stellar absorption lines shallower together. We asked whether the fraction inferred from iron on 11 August 2021 would predict nickel and titanium on 31 August. **It failed.** A modest change in the assumed stellar rotation can make ordinary simulated transits pass the very same test on both nights.

![The inferred fractions rise together with assumed rotation. In controls with no extra light the fraction of false passes rises from zero to 84.3 percent.](rotation.png)

## Two transits, one prediction

The planet covers patches of the rotating star in sequence. This removes a different slice of the stellar spectrum at each time. We fitted that moving absorption pattern separately on each night and looked for an extra contribution fixed in the star's frame. The [prediction and prior work](plan.md) were recorded before opening the spectra. [Gonçalves et al.](https://arxiv.org/abs/2603.13463) studied how the local iron lines vary across this star. Here we tested the transfer of a fixed fraction across nights and elements.

| Fraction of blocked light replaced | 11 August | 31 August |
|---|---:|---:|
| Fe I, 152 lines | **−4.45 ± 1.03%** | −4.66 ± 6.53% |
| Ni I + Ti I, 74 lines | −6.63 ± 1.93% | **−1.64 ± 7.70%** |
| Ni I, 42 lines | −7.08 ± 4.46% | −0.93 ± 11.33% |
| Ti I, 32 lines | −6.05 ± 4.73% | −2.26 ± 5.12% |

Bold entries form the planned pair. A value of 100% would restore the full blocked continuum, about 2.63% of the star's flux at mid-transit. Negative values mean the residuals point against dilution. Neither primary estimate was positive, and carrying the iron estimate forward **increased** squared error by 0.068%. The uncertainties measure the scatter from deleting consecutive blocks of three exposures, with a shorter final block. They omit systematic errors in the stellar model.

At 3.50 km/s in place of 3.05 km/s the pair rose to +12.30% and +15.57%. The second reached only 2.44 of the required three working errors. A quadratic limb dependence, quadratic time trend, omitting ingress or egress, omitting the faint last exposure, and retaining sky light each failed the paired test too. See [fits](coefficients.csv), [deletions](omissions.csv) and [predictions](forecasts.csv). The latter lists pairwise tests for each mask. Only the combined Ni + Ti row was the primary target.

## Why agreement can mislead

We [specified a follow-up](speed_plan.md) after seeing that sign change. Published speeds near 3 km/s describe different quantities, including photospheric broadening and rotation inferred from light curves. [Cristo et al.](https://arxiv.org/pdf/2310.06681#page=7) discuss differential rotation and possible spot crossings. Treating the surface as rigid lets us isolate one source of error.

Of [19 assumed speeds](speeds.csv) from 2.70 to 3.60 km/s, only the exploratory endpoint at 3.60 passed the paired threshold with both elements positive. The dotted line in the figure marks the original assumption. The dashed curve shows how just changing the speed creates a similar slope in a noiseless simulation with no extra source.

We generated ordinary profiles at one speed, then measured them at another. Each draw reverses the signs of residual blocks independently between nights, keeping all velocities and elements in a given exposure together. We used the same 2,048 draws across assumptions. A pass requires both coefficients above three errors, a better prediction than zero and positive Ni and Ti on the second night.

| Generated → fitted speed in km/s | No addition | 10% restored | 50% restored |
|---|---:|---:|---:|
| 3.05 → 3.05 | 0 | 516 | 2,048 |
| 3.05 → 3.30 | 541 | 1,878 | 2,048 |
| 3.05 → 3.50 | 1,727 | 2,048 | 2,048 |
| 3.50 → 3.05 | 0 | 0 | 987 |

These [counts](mismatch.csv) describe a conditional simulation. They cannot assign a probability to the star having any particular speed. With matched rotation we also recovered all 2,048 full replacements. Deepening only a moving local line by ten percentage points produced zero joint passes. The [median fitted fractions](recovery.csv) for 10%, 50% and 100% additions were within one percentage point of the input on both nights.

The moving profile fit leaves only 3.67% and 4.56% of the squared stationary template in the two primary samples. Even the matched model missed three quarters of 10% additions. A speed error can hide half the 50% additions or create apparent light out of none. **There is no robust detection or model-independent upper limit.** An independent constraint on the velocity field along the transit chord would be needed before interpreting a positive fraction. A source duplicating the stellar absorption spectrum would escape this test.

## Data and reproduction

* Based on observations collected at the European Southern Observatory under programme 1104.C-0350(T). The [manifest](manifest.csv) identifies 41 and 43 individual 300 s spectra from [ESO](https://www.eso.org/rm/api/v1/public/releaseDescriptions/176), pipeline espdr/2.3.4. All passed the median SNR threshold of 60 over 5690–5710 Å. The final 11 August exposure scored 61.3 here. Gonçalves et al. used DRS 3.0.0, reported 39 and omitted it. Dropping it here changed the first coefficient by 0.22 percentage points.
* The [geometry](../../transitfront/outriders/shadow.py) gives 18 midpoints in transit per night, plus one exposure overlapping final contact on each. [Exposure averages](exposures.csv) include both the blocked fraction d and its velocity centroid. We use the limb angle cosine at the blocked-light photocenter. The model approximates each finite patch with a single moving profile.
* We used barycentric air wavelengths and sky-subtracted FLUX. All [254 candidate lines](lines.csv) had valid pixels. Out-of-transit cuts retained 226. For each line a straight continuum joins upper quartiles in the two flanks. After division by it, one minus the flux gives the [absorption profiles](profiles.csv). The same line selection applies to the alternate FLUX_CAL product. Weak blends, shared continuum windows, atmospheric lines, spots and errors in the limb law remain possible.
* For measured absorption A we fit (1 − d) A using the [planned linear model](plan.md). The response to added light is approximated by −d times the mean out-of-transit profile. For sensitivity tests we instead dilute A exactly by (1 − d) / (1 − d + f d) for an addition f times the blocked continuum. These injections start at the measured profile stage and bypass pixel reduction.

Run from this directory with the [repository dependencies](../../requirements.txt). The offline check starts with [individual line measurements](individual.csv.gz), rebuilds the means, solves the fits independently by singular value decomposition and replays all 17 simulation sets. The optional archive rebuild downloads 4.63 GB and caches about 840 MiB.

```sh
export OPENBLAS_NUM_THREADS=1
python verify.py
# Optional archive rebuild
python fetch.py && python spectra.py && python fit.py
python recovery.py && python speeds.py && python plot.py && python verify.py
```
