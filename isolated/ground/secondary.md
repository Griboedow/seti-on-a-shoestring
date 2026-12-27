# Predicting off-center secondary eclipses

27 December 2026, 12:47 UTC. **Exploratory on ZTF and predictive on unseen TESS sectors.** The [primary search](plan.md) was completed and [locked](https://github.com/Griboedow/seti-on-a-shoestring/commit/6aa8afa) before we compared the Gaia times and the independent [TESS clocks](../repeat/locked.csv). We have now seen those results and the ZTF residuals. The northern TESS sectors from 40 onward are still withheld. We have not accessed them.

In both ground folds, deep measurements outside the first box cluster away from phase 0.5. Use the same ZTF period and a single fixed offset from its primary epoch. The rounded offsets and widths were chosen from the locations and spans of the deep points. They do not use TESS timing refinements.

| TIC | Period in days | Secondary center in BJD TDB | Phase | Full box | Allowed center deviation |
|---|---:|---:|---:|---:|---:|
| 256299188 | 40.965953662 | 2458992.875302 | 0.460240 | 9 hours | ±2.5 hours |
| 229944268 | 22.462614127 | 2458767.638613 | 0.716010 | 3 hours | ±1 hour |

The [machine-readable forecasts](secondary.csv) use days for duration and tolerance. The nominal center is epoch plus an integer times period, including negative integers. These tolerances allow for sparse ground sampling and period drift. They are operational acceptance limits, without confidence-level calibration. Test the fixed centers first. Do not select a different phase from the TESS data. The broad prediction is a second loss in each system, roughly 15–19% and 7–10% respectively in ground light, with TESS depths sensitive to color and dilution.

We checked the same aliases and positions as in the main plan, the 40 arcsecond Chen, ATLAS, ASAS-SN, VSX and Gaia DR3 variability cones, both Villanova TIC pages, NASA TOI, OpenAlex identifier and period searches. No row in these checks establishes a previous identification. [EMONT GOLD](https://doi.org/10.5281/zenodo.24886982) and [the TESS eccentric-binary sample](https://doi.org/10.3847/1538-3881/ae18c4) examine eccentric systems. Detailed membership checks are underway. The distinct question is whether these ZTF-only phase and depth predictions transfer to the held-out sectors. We make no priority claim. A match would support an ordinary eclipsing binary. Phase offsets alone do not measure a unique orbit.

Descriptive controls on the original ground measurements will check alternating minima, the half-period and daily aliases, separate color scans, centroid changes and phase support. They cannot change either locked forecast.
