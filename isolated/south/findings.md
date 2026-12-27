# A 63-day prediction for TIC 375033106

**Two later dimmings landed in the predicted four-hour windows.** The 67-day pattern that initially ranked first in the aperture missed all four available tests in the same data. The 63-day interval was selected by requiring compatibility with the Gaia visit. Its success on that visit is therefore built in.

![Two later TESS events at the predicted times with the local sky signal. The background changes rapidly during the second loss.](forecasts.png)

## Why try a second period?

Gaia and TESS [agreed on a broad dip](../sky/findings.md) at the location of Gaia 5480059965377428096. A [blind fit](../repeat/findings.md) missed by almost 24 days. We asked a narrower question. Could a series of eclipses passing through the measured time explain other independent dips?

The [second search](plan.md) used 55,537 exposures across 24 TESS sectors. The former reserved observations became training data. We excluded all measurements within one day of the Gaia time from scoring. The best solution covered [seven other events](training_times.csv), each passing in two apertures. Its period of 63.35393 days and four-hour duration were [locked before examining eight later sectors](prediction.md). The last digits identify the tested grid point. They are not timing uncertainties.

## Held-out predictions

The new data contain 87,830 quality-selected exposures. Of those, 86,229 have enough local reference data. We measured the same windows in the two apertures. Each contains 72 exposures of 200 seconds.

| Sector and date in BJD TDB | Weaker score | Missing e⁻/s | Expected e⁻/s | Target distance | Neighbor distance |
|---|---:|---:|---:|---:|---:|
| 61 · 19 Jan 2023 | 11.35 | 6.65 | 7.82 | 0.16 px | 0.49 px |
| 65 · 26 May 2023 | 11.15 | 6.37 | 7.69 | 0.27 px | 0.90 px |

The combined score is 15.91. Of 1,993 phase translations with at least two covered events, only the original reached that score. The earlier 67-day solution got 0/4 and the fitted brightening control 0/3. At 48 nearby integer-day offsets, zero boxes reached the individual threshold of three. All 48 did after adding a model eclipse with the expected Gaia depth. These checks test the adopted box and the observed noise. Shifts overlap and the errors can be correlated.

**Background caveat.** In sector 61 the large sky change precedes the loss. In sector 65 the background changes rapidly during the predicted event. Its summed background score reaches 127 on an empirical scale. This is correlated light in the field and the scores have no Gaussian significance interpretation. Both difference centers lie closer to the target than to similarly bright TIC 375033107. Gaia separately resolved the neighbor, but TESS cannot fully separate this pair.

We therefore [tested the fixed prediction again](../late/findings.md) against an explicit low-background rule. Sector 98 passes. The later check strengthens the eclipse interpretation. No claim of a unique physical orbit follows.

## Reproduce

[Earlier work and aliases](../repeat/southern.md) · [Sector split](all.csv) · [Training apertures](train.csv.gz) · [Top fits](trials.csv) · [Reserved apertures](test.csv.gz) · [Rank comparison](validation.csv) · [Events](events.csv) · [Images](pixels.npz) · [Positions](localization.csv) · [Injections](injection.csv)

```sh
python isolated/south/verify.py
python isolated/south/validate.py
python isolated/south/plot.py
```

The [verifier](verify.py) separately sums each test box for the two training fits and all 6,000 phase shifts, then remeasures both difference centers. Add `--zips` for the FITS hashes. To retrieve data use the [first cutouts](../sky/methods.md) and [repeat products](../repeat/findings.md) followed by `sectors.py --fetch`, `phot.py` and `phot.py --test` here. Check the [training](train_files.csv) and [test](test_files.csv) manifests. Use `validate.py --extract` to replace the saved image stamps. Run `fit.py` in a working copy to compare the period grid against [the original fit](locked.csv). Aperture times are BJD TDB minus 2457000.

The [photometry](phot.py) subtracts each sector's pixel median and fits a plane to the remaining sky twice, clipping variable pixels after each fit. The second fit supplies fluxes. The last mask supplies the sky count and uncertainty term. The [later test](../late/findings.md) uses its own sky estimators.

[Overview](../README.md)
