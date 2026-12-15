# Reproducing the geometry audit

Start in this directory with Python, NumPy, pandas, SciPy, requests and matplotlib. The committed tables suffice for all calculations. No Kepler light curves or telescope credentials are needed. To keep the array work on one CPU thread set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before running. The individual steps below use only the enclosed inputs and the neighbouring survey's three small CSV files.

~~~sh
python angular.py
python scenarios.py
python fits.py
python dynamics.py
python early.py
python viewing.py
python apsides.py
python displacement.py
python verify.py
python plot.py
~~~

The frozen [protocol](protocol.md) covers the original geometry audit. Interpreting the integral-day epochs, the additional 2012 integrations, the random viewing-area comparison, light-time check and individual eccentricity scans are follow-up diagnostics. No outcome here enters the survey's selection or validation rule.

## Inputs and split

- The [predictions](../relay/predictions.csv), [planet catalogue](../relay/planets.csv) and [mask](../relay/mask.csv) fix ten directions, clocks, radii, orbital scales and exclusions. We never use the ranking scores in these files.
- [support.csv.gz](support.csv.gz) records only cadence time, quarter, KIC, nominal beam fraction w, direct weight d and four-time coefficient h. No measured flux is included. [quarters.csv](quarters.csv) gives early quarter boundaries. These two files can optionally be rebuilt with the early-only archive cache described in [relay](../relay/README.md) by running `python support.py`. The loader accepts only entries in each early manifest with Q ≤ 8. It uses quality flags and finite-value checks on SAP and PDC-SAP, dates, the rolling valid count and the original transit mask. No later manifest is read.
- [sources.json](sources.json) contains the live [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html) query and exact journal table URLs. Optional `python sources.py` refreshes the small metadata extracts when the ignored download cache is empty. The query retains the [Q1–Q12 and DR25 KOI catalogues](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_KOI_docs.html) and selected named literature solutions. Earlier fits share Kepler observations. A different pipeline does not guarantee independent errors.
- [early_times.csv](early_times.csv) is the restricted [Holczer et al. Table 3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/225/9/table3) subset. When the [timing project's local source file](../timing/sources.py) is present, the extractor first checks the KOI and expected time before decoding measurement columns. Both expected and actual times must be in BKJD 120.54–802.34. BKJD is BJD − 2454833, so add 67 days to the catalogue's expected time. The 874 rows yield 567 accepted transits after excluding overlap flags, outliers, and errors outside (0, 30] minutes. With no local source file the included subset is retained. Interpolate the accepted observed-minus-catalogue timing offsets separately per planet, hold outside endpoints and use zero shift below four timings. This moves the orbital phase only. Measurement noise, long gaps, differing clocks and uncertain transit durations limit this diagnostic.
- [states.csv](states.csv), [stars.csv](stars.csv), [tilts.csv](tilts.csv) and [chords.csv](chords.csv) come from [Judkovsky et al. (2024)](https://doi.org/10.3847/1538-3881/ad16e2), Tables 6, 3, 1 and 2. [early_elements.csv](early_elements.csv) is a transcription of orbital values in [Migaszewski et al. (2012)](https://arxiv.org/abs/1205.0822), Tables 5, 6 and 9. Additional input numbers are beside their equations in [fits.py](fits.py).

## Response

For each usable cadence average all valid signed choices of the original four-term contrast within its quarter. Deposit every shifted term onto the two bracketing valid exposures with its linear interpolation coefficients. Multiply by w at the unshifted time and sum into h. Preserve only rows with h or d nonzero. The unshifted coefficient d is w where at least one choice is valid. We reproduce all 322 original episodes and all ten sums of squared direct weights.

Compute w for a trial orbit at nine subcadence midpoints per 29.4244 minutes. The [survey's geometric inequalities](../relay/protocol.md) include the receiving planet's silhouette. Define

    R(w) = (h · w)/(h · w₀)
    direct(w) = (d · w)/(d · w₀)

where w₀ is the frozen beam. For an episode restrict the direct sums to that group of nominal cadences. A zero direct overlap means no accepted subsample in those cadences, even if an event might have occurred elsewhere. The weighting assumes a unit signal in the normalized light curve throughout the geometric window. This isolates overlap and control cancellation before nonlinear filtering or flux clipping. It omits dilution, power, time-variable gain and noise. The [independent early injection audit](../relay_tests/findings.md) addresses photometric sensitivity.

For fixed sky radii p and q, relative projected angle δ and node rotation θ, the squared separation is

    (p − q)² + 4 p q sin²[(θ − δ)/2].

At each sub-exposure solve the inequalities for the angular intervals passing both separation cuts. Sort interval endpoints on the circle, sum the signed responses and integrate the length above threshold. [angular.py](angular.py) checks this against direct rotations at 57 angles for each pair and sign. The uniform-node reference allows retrograde orbits and averages the two chord signs equally. The angular probability is geometric, without any light-curve probability model.

## Conditional geometry

Following the few-degree scale suggested by [Fabrycky et al. (2014)](https://arxiv.org/abs/1202.6328), use an isotropic first normal and a second normal drawn with density proportional to exp(κ n₁·n₂), κ = 1/σ² in radians. This gives a Rayleigh-like small-angle distribution. Use 100,000 independent proposals per pair and scenario. Draw absolute impacts from split normals about the reported DR25 values with side masses proportional to the asymmetric widths. Truncate to two transits. Treat these summaries as approximate likelihoods. Errors in stellar density, joint fits and limitations of catalogue uncertainties near grazing or central transits are omitted.

For each proposal write c = |cos i| = b/A, s = sqrt(1−c²) and A = (a/R★)(1−e²)/(1+e sin ω). The eccentric impact relation uses inferior conjunction. We put the actual transit clock at the local minimum in projected separation when solving Kepler's equation. Marginalizing over signs and relative node gives an importance weight proportional to

    I₀(κ s₁ s₂) cosh(κ c₁ c₂) / (A₁ A₂).

The inverse scales are the Jacobians for proposing in b. Evaluate in log space. After resampling, choose the same hemisphere with probability logistic(2κ c₁ c₂) and a relative angle from von Mises(0, κ s₁ s₂). The effective proposal count exceeds 10,400 in every scenario. We use 4,096 resampled circular trials per case and 1,024 eccentric trials, with fixed seeds. Conditional binomial standard errors are at most 0.74 and 1.53 percentage points respectively. These omit the proposal approximation and uncertainty in the population. The clock sensitivity uses matched draws.

[fit_sensitivity.csv](fit_sensitivity.csv) compares catalogue chords with both signs and with [Rowe et al. (2014)](https://ui.adsabs.harvard.edu/abs/2014ApJ...784...45R/abstract), [Ofir et al. (2025)](https://ui.adsabs.harvard.edu/abs/2025AJ....169...90O/abstract), [Gautier et al. (2012)](https://arxiv.org/abs/1112.4514) and the papers in the [findings](findings.md) when both impacts exist. Judkovsky run comparisons use signed b₀ + (db/dt)t and differences in projected Iₓ to first order. They do not reconstruct full trajectories from marginal summaries. For light travel impose the same distant wavefront time with a planet's correction [z(t) − z(transit)]R★/c, keeping each observed transit fixed.

## Dynamical checks

Convert the astrocentric Table 6 states to a Newtonian barycentric system using the authors' G = 6.674279896547770 × 10⁻¹¹ SI. Their x axis points toward Earth. The initial vis-viva semimajor axes match the published values within 10⁻¹⁴. Use stellar radii from Table 3 and planet radii from Table 1 with 695,700 and 6,371 km as units. Integrate with DOP853 at relative tolerances 10⁻¹⁰ and 2 × 10⁻¹². Find front-side transit minima by bracketing the zero of the derivative of projected separation squared. In [integration checks](integration_checks.csv), changing tolerance moves a model transit by at most 0.96 seconds and leaves all tabulated responses unchanged. These checks cover arithmetic and time convention diagnostics, without establishing long-term stability or uniqueness of the inferred orbits.

The integer T₀ field is three characters in the [journal table](https://content.cld.iop.org/journals/1538-3881/167/3/103/revision1/ajad16e2t6_mrt.txt). Preserve that day and add only the fractional part of the earliest archived cadence. For Kepler-27 the tabulated day is 133 while the archive starts on day 131. [dynamics.csv](dynamics.csv) compares the literal epochs, first fractions, an exact half day, the source-only offset, an empirical warp for each planet, a rigid rotation of the receiving orbit to align initial nodes, and survey radii. The four additional fixed-orbit rows cross two choices of shape and two choices of node. Each uses the same measured early transit clocks, with osculating sky elements from [elements.csv](elements.csv). These are interventions on the geometry only.

The 2012 paper used roughly the first 500 observing days. Their printed epoch JD 2455964.51128 is described as the first observation. Our corresponding first long cadence is near 2454964.51. At the printed epoch, the osculating phases of c and d differ from the survey clocks by about 0.224 and −0.078 cycles. Subtracting exactly 1,000 days leaves less than 0.0018 cycle for every solution. We use that alternative as an explicit hypothesis. Adopt the quoted 0.95 solar masses, parent-model stellar radii from Tables 2 and 4 and survey radius ratios. Use astrocentric positions and canonical barycentric momenta, with two alternate velocity conventions. Even then the principal integrations miss measured transit times by median absolute offsets of 44–132 minutes per planet and model, much larger than their 6–7 minute timing errors. We use only their approximate geometry after interpolated timing corrections as a comparison. The velocity conventions alter the retimed R by less than 0.003. See [early solutions](early_solutions.csv), [timing checks](early_element_clocks.csv) and [episode responses](early_solution_windows.csv).

[viewing.py](viewing.py) rotates the observer around fixed instantaneous ellipses, sampling uniformly in solid angle inside the narrowest necessary transit band. We solve for the actual front-side projected minimum, allowing grazing transits. Twelve scrambled Sobol sets of 65,536 directions estimate the sky fractions and numerical scatter. The aligned comparison rotates each orbital plane about our sightline to align its projected node, preserving our observed chord. These are geometric selection factors without a model of system formation, dynamical evolution or detectability.

[apsides.py](apsides.py) uses two grids of 36 and 72 pericentre angles per noncircular planet. [displacement.py](displacement.py) separately perturbs signed e cos ω and e sin ω from −0.100 to +0.100, fixing inclinations and minimizing projected separation at the transit epoch. The first crossings from zero use a grid spacing of 0.001. A blank indicates that no such crossing was found within the transiting grid. The edge-on first-order derivatives are checked numerically. A median displacement divides the magnitude of the exact local sky-x derivative times 0.01 by Δz tan(2°), weighted over visible nominal sub-exposures by d. Holding a fixed density, circular catalogue clocks and all other elements fixed isolates sensitivities, with no attempt to infer actual parameter values from a signal.
