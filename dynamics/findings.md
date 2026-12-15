# Does an orbital perturbation steer a body back toward 1 au?

The screen found **no excess of transverse accelerations pointing back toward 1 au**. The most responsive object in the near-Earth subset, **2006 RH120**, failed to show a consistent predictive advantage for a simple feedback law. **2013 XY20** has one discrepant observing sequence worth a data-quality review. Neither result supports a technological origin.

## Population screen

The [JPL SBDB query](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html) on 2026-12-15 returned 642 asteroid-type records with at least one reported nongravitational parameter. Of these, 592 bound near-Earth objects had |A₂|/σ ≥ 3. Negative transverse coefficients occur in 425 of the 592. The [Yarkovsky effect and asteroid delivery mechanisms](https://arxiv.org/abs/1212.4812) can generate this sign imbalance.

A controller that tends to restore the heliocentric osculating semimajor axis *a* to 1 au could brake above the target and accelerate below it. For *a* within 0.05 au of 1 au at epoch JD 2461200.5, **19 of 38** objects had the appropriate sign. Randomly reassigning the observed signs within four strata split at absolute magnitude *H* = 24 and eccentricity *e* = 0.20 gives **22.05** expected. The exact one-sided probability of at least 19 under this conditional null is 0.972. The calculation uses a convolution of hypergeometric distributions. Narrower windows and a 5σ cut also showed no excess. See [sign tests](sign_test.csv) and [the 38 objects](near_earth.csv).

The thresholds are exploratory. Detectability selects a biased sample, a catalog epoch may lie outside the observational arc, and encounters can dominate the changes in *a*. The sign test probes only a proposed tendency to restore heliocentric *a*. Holding a particular distance or phase relative to Earth would require a different model.

## 2006 RH120

This former temporary satellite of Earth ranked first by |estimated drift| / |*a* − 1| in the 38-object subset. The ranking proxy assumes transverse acceleration A₂/*r*² and uses the two-body orbit average 2A₂ / [*n a*²(1 − *e*²)] with mean motion *n* in radians per day and distances in au. Its reciprocal is unsuitable for predicting return times during close encounters. Across the actual observation span the [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) trajectory crossed 1 au in osculating *a* six times.

The local fits use all [136 optical positions from ESA NEOCC](https://neo.ssa.esa.int/PSDB-portlet/download?file=2006RH120.rwo) from eight sites over 284 days. Two Doppler measurements were excluded from the local fits. The baseline adjusts six initial state components and three acceleration coefficients, radial, transverse and orbit-normal, all scaled by 1/*r*². The feedback version adds −*K*(*a* − 1)/0.01 to the transverse coefficient. Positive *K* opposes deviations. Because the constant transverse coefficient is free, the slope alone cannot identify a particular equilibrium. Coefficients in [the fits](rh120_fits.csv) are in units of 10⁻¹¹ au/day².

The extra term reduced the all-data median angular error from 0.798″ to 0.752″. **It worsened three of four withheld campaigns**, including the final June 2007 campaign, where the median error rose from 10.83″ to 12.29″. Both models extrapolated poorly. Changing the weighting from site-date balancing to individual observation weights preserved this direction of change.

![Median angular errors from four omitted campaigns](rh120_holdout.png)

This retrospective test uses differential corrections around full-arc JPL solution 55, which already incorporates information from the withheld periods. It is not a blind orbit determination. The variation equations use Sun, Earth and Moon gravity gradients and a differential light-time correction. The main weights use ESA errors with the total weight of repeated measurements limited per station and UTC date. [Nonlinear propagation of the fitted offsets](linearization_check.csv) changed predicted positions by at most 0.018″. Changing the ephemeris grid from three to six hours changed *K* by less than 0.000004.

For 5,000 [wild bootstrap draws](injection_check.csv), residual pairs from the smooth fit were sign-flipped in station-date blocks. Under zero injection, the central 95% of fitted *K* ranged from −0.123 to +0.131, encompassing the observed +0.12248. Injecting *K* = 1 improved the final campaign prediction in 88% of simulations when including feedback. At *K* = 0.12248 that fraction was only 9%. These are sensitivity checks under one noise model. Weak corrections could escape this test.

As a scale check, the radial coefficient of [natural minimoon 2020 CD3](https://iopscience.iop.org/article/10.3847/1538-3881/abc3bc) is 0.95 times that of 2006 RH120. The [identified Centaur booster 2020 SO](https://www.jpl.nasa.gov/news/new-data-confirm-2020-so-to-be-the-upper-centaur-rocket-booster-from-the-1960s/) has a coefficient 24.96 times as large. The [three fits](radial_controls.csv) differ in their other force terms. A single coefficient cannot classify an object. [Seasonal outgassing](https://www.sciencedirect.com/science/article/abs/pii/S0019103523004013) is among the natural alternatives.

## 2013 XY20 and a post-arc discrepancy

Seven of eleven [objects with A₃ estimates](normal_acceleration.csv) reached |A₃|/σ ≥ 3. All seven occur in the [published dark comet sample, Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11665882/). The largest nominal ratio, 10.73 for 2013 XY20, measures the fitted out-of-plane acceleration. It gives no probability for its origin.

A [search of ESA optical records for all seven](after_arc.csv) yielded just two positions after the last date used in the corresponding JPL fits. [JPL solution 25 for 2013 XY20](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2013%20XY20) ends on 2020-01-24. The [ESA archive](https://neo.ssa.esa.int/PSDB-portlet/download?file=2013XY20.rwo) and [MPC circular 2020-F182](https://minorplanetcenter.net/mpec/K20/K20FI2.html) include two positions on 2020-03-24, taken 24 minutes 49 seconds apart at T12, Maunakea.

Both positions fall away from the nominal topocentric prediction by **0.907″ and 0.960″**. Horizons reports a formal 3σ semimajor axis of 0.448″ before including the observation errors. The two offsets rank highest among [79 positions](xy20_astrometry.csv) after scaling by the Horizons error ellipse and ESA coordinate errors. Errors between points can be correlated and the earlier positions largely overlap the trajectory fit. These ranks cannot be turned into a detection significance.

The along-track offsets correspond geometrically to 29–30 seconds of apparent motion, leaving 0.26–0.31″ across the track. This does not establish a timing fault. Both measurements enter the ESA fit with residual distances of only 0.060″ and 0.115″. The JPL solution was calculated after the March observations and may have rejected them. Archive versions and model choices matter.

The [MPC ADES records](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) reproduce the ESA-based offsets within 0.012″. Both archives describe the same exposures. On the same night at the same station, [control object 2020 CF2](xy20_control.csv) was only 0.008″ and 0.036″ from its JPL solution. Its arc includes that date and its exposures lasted 720 s versus 960 s for 2013 XY20. This comparison cannot rule out a problem confined to one sequence. The appropriate follow-up is to audit the original T12 images, timing and rejection flags. Neither point establishes a maneuver.

## Reproduction

Run `python -B run.py` from this directory with NumPy, pandas, SciPy, Astropy, requests and Matplotlib installed. This regenerates the analysis tables and figure from the saved responses without network access. [Queries and retrieval times](raw/queries.tsv) record the [JPL SBDB filters](https://ssd-api.jpl.nasa.gov/doc/sbdb_filter.html), Horizons calls, [ESA NEOCC downloads](https://neo.ssa.esa.int/computer-access) and MPC requests. The ADES cache retains the four matching T12 records and omits null fields. The [SHA-256 manifest](sha256.txt) covers the cached inputs. Verify it before rerunning, since the run also regenerates this manifest. For fresh data use a separate copy with an empty raw directory. If a reference orbit has changed, version checks intentionally stop a mixed-solution fit.

The [2006 RH120 astrometry table](rh120_astrometry.csv) includes observer codes and local residuals. In the model table, window 0 uses all data and windows 1–4 omit September 2006, December 2006, March 2007 and June 2007 respectively. The sign and feedback tests were exploratory and do not estimate the abundance of technology.
