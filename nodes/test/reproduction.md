# Reproduction and data dictionary

This is the [second, dynamical forecast](../forecast.md) for four specific pairs. The [operational details](plan.md) describe the auxiliary diagnostics. The [main survey](../../relay/README.md) provides the light-curve preparation and archive provenance. These scripts make no network requests.

Use Python, NumPy, pandas, requests, SciPy and matplotlib. Run from this directory. The quarter cache must contain the same four stars' early and late manifests and compressed columns under the survey scratch directory. The original source is [Kepler long-cadence data at MAST](https://registry.opendata.aws/stpubdata/). Only the four KICs 6541920, 9020160, 10130039 and 5792202 enter this analysis. The rest of the survey is independent of these programs. No full-mission light curve is stored in this directory.

~~~sh
python trial.py
python inject.py
python coefficients.py
python shoulders.py
python separate.py
python bootstrap.py
python timing.py
python verify.py
python precision.py
python direct.py
python mask_plot.py
~~~

If the quarter cache is still arriving, the first two programs accept `--watch` and use each half only once the archive process has written its completed manifest. They keep working files under the ignored `scratch/` directory. Only a fresh run or its exact continuation is supported. Input hash checks guard against resuming under changed assumptions. Use an empty working cache if rerunning a modified analysis.

## Scores

- [orbit.py](orbit.py) imports the original [four-time estimator](../../relay/model.py) and [orbital equations](../dynamics.py) without changing them. For the later half it restarts the same DOP853 solution at BKJD 808 and integrates through day 1620. Both halves use the same adopted state, stellar and planetary radii, epoch correction, nine sub-exposure midpoints per 29.4244 minutes and 2° half-angle. The axes of the published solution point toward Earth in x, with y and z on the sky. The beam must clear the receiver and both planets must clear the star. The shifted controls continue to use catalogue periods. The integration comparison uses relative tolerances 2 × 10⁻¹² and 10⁻¹⁰ on every exposure with nonzero predicted visibility and every sixteenth exposure elsewhere.
- [trial.py](trial.py) verifies the hashes of the original survey and predictions, checks the circular scores on the early data only, and reproduces all four early geometric responses. It computes the rotation score on normalized PDC-SAP and saves the eight rows in `primary.csv`, other photometric and telemetry channels in `diagnostics.csv`, per-quarter contributions in `quarters.csv`, group boundaries in `episodes.csv`, geometrical overlap in `overlap.csv` and convergence checks in `numerics.csv`. The table `decisions.csv` applies the forecast rules. Only after all four main results are saved can `timing.py` read the later measured transits.
- The four weighted sums are direct, first, second and both. The contrast is direct − first − second + both. The score divides by the square root of the sum of squared usable visibility weights. Components are sums of normalized residuals. A standardized z and a one-sided upper rank compare the unrotated score with 9,999 quarter rotations. For failed coverage the original software reports placeholder z = 0 and rank = 1. In `descriptive.csv` the diagnostics show unfiltered ranks for visibility, including objects already excluded. Alternative baselines are exploratory, chosen during the Kepler-27 investigation. They do not enter any decision.
- In `overlap.csv`, gain is the four-time numerator for a unit dynamical beam divided by its direct squared weight. Direct cosine is the normalized dot product of dynamical and circular exposures. The column `circular_on_dynamical` is the response of the original circular test to dynamical light, relative to its own matched beam. The reverse ratio uses the new test on circular light. Exposure sharing for gained and lost events is defined in [the plan](plan.md).
- [inject.py](inject.py) adds light to PDC-SAP before the moving median, scatter normalization, clipping and contrasts. The full-visibility amplitude is a fraction of each quarter's median valid flux. `injected.csv` contains all exact-geometry injections, `shifted.csv.gz` all shifted cases and `sensitivity.csv` their counts. Each quarter has its own existing random offsets. For a given repeat, the synthetic signal and test are shifted together while gaps, noise, transit masks and the two control periods remain fixed. Coverage can therefore differ among repeats. This measures sensitivity to position on the real light curve. It is not a new observing campaign.
- [timing.py](timing.py) requires a valid score ledger and all four decisions. It extracts just the eight relevant planets and the available later quarter intervals from the locally cached [Holczer et al. (2016) Table 3](https://doi.org/10.3847/0067-0049/225/1/9) via the [survey's earlier data source](../../timing/sources.py). It reuses the supplied restricted `later_times.csv` if that upstream cache is absent. Both expected and measured transit times must be inside the quarter. Flags for overlaps and outliers are excluded and timing errors must be positive and at most 30 minutes. Solve for a front-side minimum of separation from the star. Each residual is measured time minus model time. The mask margin uses the catalogue duration, one full cadence of padding and half an exposure of integration. It is a timing diagnostic and cannot rule out every transit-shape error.
- [verify.py](verify.py) independently evaluates the first 32 phase offsets per half by direct array shifts and validates the overlap, individual event sums, decisions and baseline injections. It also recomputes the exploratory alternative filters for all four pairs.

- [precision.py](precision.py) compares every later weight with a tighter DOP853 integration. This is a diagnostic only. [direct.py](direct.py) reports single-quarter exclusions and direct-only ranks on the same support. In `direct.csv` the value −1 means no quarter was dropped. The direct amplitude estimate is the weighted sum of clipped direct residuals, converted back into ppm with each quarter’s scale, divided by the sum of squared usable weights. The rotation quantiles apply the same estimator to each shifted geometry.

## Kepler-27 diagnostics

[The follow-up analysis](mask.md) gives the physical interpretation and its limitations. The [coefficient extractor](coefficients.py) translates linear interpolation to a weight on each contributing native cadence. First and second are the positive control weights before subtraction. Cadences shared by events require summing their coefficients. The stored `index0` is the zero-based index on the regular quarter grid and `cadenceno` is the original Kepler long-cadence number. The direct and control sums are checked against the photometric calculation in both halves. [shoulders.py](shoulders.py) performs the two baseline interventions, evaluates the analytic mask effect and builds local profiles. [separate.py](separate.py) separates the slope and baseline windows in time. [bootstrap.py](bootstrap.py) holds the empirical quarter scale fixed in the two conditional residual-block experiments.
