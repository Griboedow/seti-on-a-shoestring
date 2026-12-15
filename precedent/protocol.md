# Did the same flashes occur in the Kepler years?

Five of the [twelve TESS predictions](../facets/predictions.csv) have independent Kepler observations. Test all five, regardless of the later TESS outcome. We wrote this plan after selecting the early TESS peaks and before computing the statistic on Kepler or seeing the later TESS scores. Four systems already contributed data to a [different Kepler study](../relay/protocol.md). The fifth, Kepler-1193, requires an additional download. Ephemerides use earlier transit information, so these light curves were never fully blind.

| Planet | KIC | Phase in units of 1/360 |
| --- | ---: | ---: |
| Kepler-25 b | 4349452 | 16 |
| Kepler-1193 b | 12401863 | 152 |
| Kepler-403 d | 9886361 | 37 |
| Kepler-1130 b | 9006186 | 272 |
| Kepler-134 c | 11547513 | 120 |

Use the same [TESS geometry, periods, epochs, transit masks and peak statistic](../facets/protocol.md) on all available Kepler long-cadence quarters. Substitute Kepler time zero, quality flag and cadence spacing, including one cadence of margin in place of two minutes at the mask. Skip quarters with fewer than 500 paired measurements after masking. Average the model over nine evenly spaced subexposure midpoints across each cadence. Fit the same four nuisance harmonics with the same weighted phase bins. Require at least six contributing quarters, at least two thirds positive, positive median peak in both corrected and aperture flux, positive score and upper random-phase rank ≤0.01 for each of the five. Use the same 99,999 independent per-quarter random placements as in TESS. Persistent astrophysical phase curves and errors near eclipses can still pass.

Test detection at the **exact** forecast, adding time-integrated synthetic light before filtering. Repeat at 10 and 30 ppm and at the early TESS median peak. Also report recovery at up to 60 evenly distributed allowed orientations per star at the same strengths. The real signal and the synthetic signals use the same test. This asks if Kepler could detect a persistent reflector with the adopted ephemeris and brightness. It assumes the same contrast in two different bandpasses and stable geometry over years.

The ratio of orbital radius to stellar radius from the composite catalogue sometimes differs appreciably from the ratio inferred from the separately reported AU and solar radii. Report that comparison and the drift relative to the Kepler catalogue transit clock. Keep such checks separate from the fixed predictions. A surface that turns or a body that drifts could evade the test.
