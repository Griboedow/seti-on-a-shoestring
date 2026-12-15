# Calculations and reproduction

Run these commands in this directory with NumPy, pandas, requests, SciPy and Matplotlib installed. A complete run uses the repository's [planet catalog](../relay/planets.csv) and [list of directions](../passage/schedules.csv). It needs no flux files or results from the photometric search.

```text
python run.py
python checks.py
python figure.py
```

[inputs.py](inputs.py) reads the Holczer tables already held by the other timing studies. If those caches are absent it retrieves only the catalog tables named in the [timing](../timing/sources.json) and [transits](../transits/manifest.json) manifests, into local `scratch/`. The [formal uncertainty supplement](catalog_errors.csv) contains the matching entries from the [NASA Exoplanet Archive cumulative KOI table](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html). The original query and table hashes are in [inputs.json](inputs.json). To repeat that query in a new copy, omit the supplement. Match on both KIC and KOI and check period, epoch and symmetric error columns. VizieR metadata and later KOI releases can change the input hashes.

## Dates and data quality

We use the first and last long-cadence midpoints of each quarter in [DR25 release notes, Tables 1–2](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/KSCI-19065-002DRN25.pdf#page=8). Approximate the boundaries as MJD − 54832.5. This approximation neglects the target-dependent time correction at quarter boundaries only. For each direction enumerate the dates in the frozen schedule with both nominal endpoints in one quarter. Each nominal early opportunity is counted once even if a particular target was unavailable. The modeled events use the [Kepler time convention](https://archive.stsci.edu/kepler/manuals/archive_manual_jul2011.pdf#page=15) in days relative to BJD 2454833.

The [Holczer et al. catalog](https://doi.org/10.26093/cds/vizier.22250009) gives the expected linear time tn relative to BJD 2454900 and the observed-minus-calculated residual in minutes. Form the observed BKJD as tn + 67 + (O−C)/1440. Use the nearest cycle of the search's catalog clock to the tabulated expected time. The difference between the observed date and this catalog prediction, in minutes, is the delay. Adding the published residual directly to the search prediction would mix different linear ephemerides.

All 44,421 early records in the sample agree between the local Table 3 snapshots. Of these, 30,439 have positive finite timing uncertainties, a finite delay and zero outlier and overlap flags. Require a constant cycle offset and period agreement within 0.5% of Table 2. Kepler-616 d has a 25.534 versus 51.067 day discrepancy. Of the [899 planets](planets.csv), 667 pass the cycle rule and have eight usable timing measurements. The rest consist of that mismatch, 210 without early rows and 21 with too few usable epochs. Holczer's fitted linear ephemerides and catalog flags draw on the full mission. The calculation uses only individual transit measurements up through Q8.

## Estimating delays

At each endpoint require clean transits on both sides within 2.5 periods. Linearly interpolate the bracketing delays for the raw comparison. For the main estimate use weighted least squares on the nearest eight clean epochs, regressing delay on relative cycle. Use inverse squared errors, with a floor at 80% of the planet's median error. Raise that floor to at least 1.4826 times the median absolute deviation of consecutive-cycle differences divided by √2 if at least six differences are available. This can absorb real variation and the flags can discard true excursions. Tabulated errors have limited precision.

The measurement variance of a linear estimate with weights h is Σ h²σ². The noise-only control uses this variance with independent, centered Gaussian errors and 128 equal-probability midpoint quantiles. It keeps both pulses on one cadence grid. We estimate the chance of a same-sign miss in both alternating fits from the two Gaussian tail products. The estimates share an error floor. No error model here treats overlapping windows or multiple trips as independent trials. The 22,304 omitted-epoch checks require eight other measurements and the same bracketing test. They hold out the central measurement from the fit while sharing catalog elements and uncertainty floors.

## Departure and arrival

Let t be a scheduled departure, τ its duration and n = (t−E₀)/P and m = (t+τ−E₁)/Q the two fractional cycles. Perturbing the antipodal phase equation at that pair of dates gives

```text
A = Q / (Q − P)                  B = −P / (Q − P)
δt = A d₀ + B d₁ − B δτ         δarrival = δt + δτ
d₀ = δE₀ + n δP                 d₁ = δE₁ + m δQ
δτ = τ (P^(−1/3) δP + Q^(−1/3) δQ) / (P^(2/3) + Q^(2/3))
```

Use one time unit throughout. For the main timing exercise replace d₀ and d₁ by the two observed local delays and keep τ fixed. The sign of B matters, especially for anticorrelated transit timing variations. A second calculation replaces each period by the local fitted slope plus the catalog period, then recomputes A, B and τ. Timing derivatives need not represent real changes in orbital radius. Both estimates approximate unobserved phases between transits.

The catalog exercise propagates the four coefficients above with zero or −0.9 epoch-period correlation within each planet and no covariance between planets. Use the larger endpoint standard deviation as the common shift for the illustrative noise fraction. The median formal uncertainty of the duration alone is about 0.011 minutes. The separate error box adds twice the absolute coefficient-weighted reported errors at each endpoint to the absolute light correction. The box is a sensitivity test without a confidence level. We do not add catalog errors to empirical timing residuals.

For light travel let L be the line-of-sight orbital radius at inferior conjunction divided by c. Compute L from the catalog semimajor axis in stellar radii, impact parameter and median host radius. The transit's local geometric instant is later than its observed epoch by L after removal of common star-to-observer distance. Add A L₀ + B L₁ to both endpoints. For nominal departure longitude θ from conjunction, subtract L₀ cos θ at departure and add L₁ cos θ at the antipodal arrival. Evaluating at the nominal angle is a first-order approximation. Paths from different emission sites could change this correction.

## Sampling and orbital geometry

In units of one 29.4244 minute cadence let u be uniform on [−0.5, 0.5). The other endpoint has phase v = wrap(u + τ/cadence) on the same interval. Both impulses land in the designated three samples exactly when |u + departure shift| < 1.5 and |v + arrival shift| < 1.5. [propagate.py](propagate.py) integrates the intersection of those intervals. A shift within one cadence guarantees retention. At two cadences an instantaneous pulse is lost. No actual subcadence timestamps were read.

The [eccentric calculation](eccentric.py) uses eight equally spaced periapse longitudes for each planet with fixed orientation across trips. At tentative departure longitude θ and arrival longitude θ + π, convert true anomaly to mean anomaly and subtract the value at transit. Preserve the integer branches of the catalog schedule. Solve for the departure angle at which the two orbital times differ by the travel time. One variant keeps τ fixed. Another scales τ by [(r₀ + r₁)/(a₀ + a₁)]^(3/2), using the instantaneous radii and an antipodal transfer with apsides at those radii. Include light time at conjunction and at the two emission positions. This allows endpoint impulses, assumes common prograde orbital planes and ignores three-body forces. A derivative bound must guarantee a single continuation of the chosen branch. We report the equal-orientation grid mean and separately the eight aligned cases. No prior probability for either geometry is implied.

The [screen](design.md) requires at least eight supported trips in three quarters and two thirds coverage. For at least 90% of these, both alternating fits and the smoothed prediction plus twice its propagated error must fit inside one cadence. Inflate each local fit error by the square root of reduced chi-squared when above unity for this screen. The catalog box must also fit inside one cadence for at least 90% of nominal early and late trips separately. [Numerical checks](checks.json) compare direct phase solutions, all 16 catalog box corners, a fine cadence grid and independent scalar Kepler roots. Direct box propagation changes a few marginal counts and leaves the 87 selected directions unchanged. With 1,024 random early opportunities, increasing each angular grid from 8 to 16 changes the average e = 0.01 miss fraction by 0.14 percentage points.
