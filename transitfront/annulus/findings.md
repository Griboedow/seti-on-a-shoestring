# Did a ring around a lens block one image?

**The most suggestive pair failed at the other telescopes and in V.** The original six predictions lacked complete coverage. In a separate check requiring future coverage, all six predictions were measured and none passed.

A point lens produces two unresolved images. The fainter image contributes exactly half the magnification **above the unlensed baseline**. An opaque face-on annulus around the lens can remove that image for a finite interval, twice. The [prediction](plan.md) fixes the second dip's times and fractional depth regardless of a constant background. A real occultation could still have a natural origin.

## A pair that looked close

Of 130 [KMTNet events](../gain/conventions.md), 75 had usable windows in South Africa and Australia before peak. Five showed the expected shape somewhere on a 42-template grid. Of the [six predictions](predictions.csv), none had complete [Chilean follow-up](post.csv) at its assigned time. The central fractions for KMT-2024-BLG-0671 nevertheless looked close to 0.5. We [specified a check](reserve.md) with the other site assignments and kept the same edges.

| 0671 observations | Site-nights in the central interval | Missing fraction of lensing excess |
|---|---:|---:|
| I before peak, South Africa and Australia | 3 | +0.472 ± 0.061 |
| I after peak, Chile | 2 | +0.452 ± 0.054 |
| I before peak, Chile | 2 | +0.062 ± 0.042 |
| I after peak, South Africa and Australia | 7 | −0.142 ± 0.033 |
| V, both wings and all three sites | 11 | −0.066 ± 0.120 |

The Chilean post-peak window lacked a useful inner shoulder. [Both alternate I checks](reserve.csv) and [V](color.csv) missed the prediction. Negative values mean the star appeared brighter than modeled. Errors are propagated screening scales. Some field calibrations needed error inflation by a factor of three. The discovery center gave South Africa 97% of the weight. The four Australian observations had broad images, with field medians of 7.6–8.5 pixels. For the original leader, 1083, the Australian central measurements were brighter than modeled in all four fields, while the South African measurements were fainter in all four. [Field-night medians](field_nights.csv) near 18–20 mag provide no obvious bright saturation explanation. Calibration, atmosphere and departures from a single-lens trajectory matter. No specific cause was established.

## Check with known future coverage

We [reserved the other 124 events](coverage.md) for the reverse site assignment. Only timing, errors, observing cuts and calibration outside the test region entered the future mask. There were 775 usable trials across 41 events. Two [early shapes](alternate_predictions.csv) passed. Their measured missing fractions went from 0.487 to 0.139 in 2138 and from 0.549 to 0.094 in 1238. [None of six](alternate_checks.csv) reached the expected depth. The best future upper rank was 0.380 against a cutoff of 0.008. This check is exploratory. The windows are separate from the [earlier angular pulse test](../gain/plan.md), but event-finder clocks, calibration data and survey systematics are shared.

## How often could we see it?

[Simulations](recovery.csv) covered 42 possible annuli per event, including positions lost to gaps. Each insertion competed with the original other events for a nomination, and had to recover at least half the interval union as overlap. Counts are correlated grid trials. The 65 complete recoveries for an opaque inner-image annulus came from [only nine events](sensitivity.csv).

| Inserted loss | Paired I shape | I including night-sign test | Also passed V |
|---|---:|---:|---:|
| Fainter image, complete | 303 | 76 | 65 |
| Half opacity | 21 | 0 | 0 |
| Post-peak shift of 0.20 in z | 154 | 24 | 22 |
| Uniform source radius 0.20 u₀ | 278 | 55 | 48 |
| Before peak only | 2 | 0 | 0 |
| Brighter image instead | 146 | 22 | 17 |

Each row used 5,460 trials. Just 565 had I coverage at the exact injected positions in both wings. Optimizing over nearby positions can also select a slightly displaced interval. At high magnification the image fluxes approach equality, explaining why the brighter-image control can pass. Pairing the six predictions with the wrong events yielded seven I shape matches among 253 covered windows before the sign test. The [coverage-matched simulation](alternate_recovery.csv) recovered 171/5,208 opaque insertions in I, three with half opacity and zero when only the first wing changed.

The [uniform disk calculation](recovery.py) integrates the blocked light alone, holding calibration and the existing unobstructed signal fixed. A fourfold increase in radial and angular order changed the missing fraction by at most 0.0036 on a test grid. These estimates omit changes to event selection, survey photometry and fitted clocks. They do not give a population limit.

## Reproduce

Use the [130 original archives](../gain/files.csv) and [difference-flux convention](conventions.md). Columns labeled left and right refer to smaller and larger z, respectively. Window times are HJD minus 2,400,000. Radii are in Einstein units. From `transitfront/` with the [project dependencies](../../requirements.txt), run the commands below.

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py gain
python annulus/test_model.py
python annulus/search.py
python annulus/search.py --post
python annulus/search.py --color
python annulus/reserve.py
python annulus/recovery.py
python annulus/covered.py
python annulus/covered.py --validate
```

[Kim et al. (2016), JKAS 49, 37](https://ui.adsabs.harvard.edu/abs/2016JKAS...49...37K/abstract) describe the survey. This research has made use of publicly available data (https://kmtnet.kasi.re.kr/ulens/) from the KMTNet system operated by the Korea Astronomy and Space Science Institute (KASI) at three host sites of CTIO in Chile, SAAO in South Africa, and SSO in Australia. Data transfer from the host site to KASI was supported by the Korea Research Environment Open NETwork (KREONET).
