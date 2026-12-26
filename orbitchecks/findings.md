# Three predictions on orbital clocks

**All three forecasts failed.** Each required two features to repeat at fixed phases or signs. The strongest early choices were weak, and the measurements had limited sensitivity to small changes.

The [plan](plan.md) preceded scoring. This analysis froze its [three choices](predictions.csv) and code before its validation run. A separate calculation on these data ran in parallel with selection. The project had also used these observations for other questions. This was an archival check without strict blinding.

## Mirror phases

Of 135 phase pairs around transit at π Men c, 19 met the early height cuts. The best lay at ±106°. In nine later TESS sectors the corrected medians still looked similar, +7.83 and +7.24 ppm. But the means were **+3.98 and −3.18 ppm** and the aperture median at −106° was negative. The two sign-flip ranks were 0.172 and 0.664. We required each to be at most 0.005. Stellar variations or transit filtering could also generate paired structure.

Adding 10 ppm at both phases to the processed sector amplitudes recovered 0/135 placements. At 30 ppm the count was 99/135. This misses attenuation in processing and leakage into adjacent phase bins. The experiment has little power at the observed early medians of 9–10 ppm.

## Two alternating planets

Of 189 planets with enough depth measurements, only seven stars contributed a pair. Kepler-113 c favored deeper odd transits and b deeper even transits, using Holczer's numbering. For b the mean even-minus-odd **half difference** went from +1.04% to −2.74% of transit depth. For c the predicted odd excess shrank from +1.43% to +0.25%. The late ranks were 0.971 and 0.425 respectively. Starspots, sampling and binary contamination can cause alternating fitted depths.

Inserting a parity coefficient equal to each planet's early median reported uncertainty recovered 5/7 pairs. Those uncertainties ranged from 1.9% to 13% of transit depth across 14 planets. The injections made even transits deeper for the lower KOI number and shallower for the higher.

## Eight transit times

We compared 29 planets at eight starting positions each. At Kepler-686 b the winning shift was five slots right. Both estimates of the pattern's amplitude changed sign in 24 later blocks. The fundamental gave +0.90 then −0.18 min, the third harmonic +0.12 then −0.10 min. Late ranks were 0.695 and 0.875. No single-frequency control passed in 29 trials. Ordinary gravitational perturbations can generate multiple frequencies.

At the reference origin, adding one early median timing uncertainty recovered only 4/29. In a [follow-up sensitivity check](timing_power.csv), changing the origin gave **4–23 recoveries out of 29** at the same strength. Fitting a slope within each block affects phases differently. Under equal independent timing errors the fundamental projection multiplies the single-event standard deviation by 0.92–1.78 depending on phase. At four uncertainties 230/232 placements were recovered. Origins reuse the same data. The median uncertainty across planets was 1.4 min.

## Scope and reproduction

[Block estimates and ranks](checks.csv) use the forecast direction. Pairing adjacent late blocks also gave no passes. Sign flips assume independent, symmetrically distributed errors across blocks. Red noise, selection flags and shared ephemerides can violate that assumption. The threshold is local to these forecasts. [Recovery counts](recovery.csv) require beating the original winner and passing the late checks. Kepler injections leave published flags, uncertainties and missing transits unchanged. These tests give no survey-wide limit on technology.

From this directory with the [project dependencies](../requirements.txt), run

```sh
export OPENBLAS_NUM_THREADS=1
python -m unittest -v
python search.py
python search.py --validate
python sensitivity.py
```

[Source code](source.py) verifies the publisher's Holczer tables and the [NASA catalog snapshot](../transits/manifest.json) by SHA-256. It caches them under `scratch/`. The TESS inputs are the [early](../glint/early_sectors.csv) and [late](../glint/late_sectors.csv) sector estimates from the [previous glint analysis](../glint/findings.md).
