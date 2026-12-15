# Do both stars in a wide binary give off excess heat?

**No pair passed both infrared thresholds among 390 nearby systems.** In 106 pairs of similar optical colour, no unusually dim component also showed strong 12 μm excess. One faint companion of HD 202410 merits follow-up as an individual infrared source. A nearby optical source complicates its interpretation. These data provide no positive evidence of technology.

The motivating idea is that an activity that spreads locally or operates around several stars could produce repeated signatures in the same bound system. A companion also supplies a comparison star with a similar history. The same shared age and chemistry can correlate ordinary stellar colours and debris production. We therefore looked for pairs in the positive tail, then tested the weaker correlations separately. See the [working design](design.md) recorded before the excess measurements were examined.

![Wide binary colour residuals, cross-band correlations and two-source image fits](wide_pairs.png)

## What the counts mean

| Test | All 390 pairs | 106 colour twins |
|---|---:|---:|
| Individual stars above both W3 thresholds | 3 of 780 | 1 of 212 |
| Pairs with both stars above both thresholds | 0 | 0 |
| Pairs with both stars above the softer threshold z ≥ 1.645 | 2 | 0 |
| Twins with a component anomalously faint in G and Ks | 2 | 2 |
| Such a component also above both W3 thresholds | 0 | 0 |

All three positive outliers were secondaries. Shuffling secondaries leaves the strict double count identically zero, so that comparison has no power. As an independent check, we replaced each component with a random one of its 125 closest held-out field analogues, excluding identical stars within a simulated pair. Summing the exact joint probabilities gives only **0.00276 expected doubles** across 390 systems under independent draws. Varying the pool from 64 to 250 gives 0.00247–0.00417. The absence of doubles is entirely unsurprising. The model omits shared age, chemistry and background.

For the softer threshold, 20,000 shuffles within matched blocks of 8–15 pairs gave a mean of 0.81 doubles, a central 95% range of 0–3 and a one-sided Monte Carlo p of 0.188 for the two observed. Blocks of 16–31 gave p = 0.080. Neither soft pair consists of colour twins. There were zero sign-reversed soft doubles. Blocks use both stars' optical colours and Ks brightness, absolute Galactic and ecliptic latitude and tangential speed. The shuffles condition on the observed marginal counts.

Adding 0.20, 0.30 or 0.50 mag of excess to **both** stars recovered both in 27.9%, 93.3% or 99.5% of the 390 pairs, respectively. Recovery in the twins was 23.6%, 95.3% or 100%. This tests the scoring rule on already selected objects at fixed errors. The experiment misses a population removed by the selection cuts, and it cannot set a general occurrence limit.

## The strongest individual sources

The three rows are the only primary-sample outliers. Δ is the positive Ks − W3 residual in magnitudes. WISE measured W3 during short visits in 2010. The repeated exposures, unWISE images and Legacy Survey infrared fits reuse those photons. They check processing and source attribution. Long-term persistence remains unknown.

| Secondary | Δ and z | Primary Δ | Observation that changes the interpretation |
|---|---:|---:|---|
| Gaia DR3 6790307118467895040, 2MASS J21162704−2829552 | +0.327, 5.13 | HD 202410, +0.019 | All 10 clean W3 frames exceed the stellar estimate. A fainter optical source lies about 5.0″ away at the WISE epoch. |
| TYC 8784-1182-1, Gaia DR3 6447718467987494784 | +0.203, 5.23 | CD−57 7864, +0.024 | A two-source fit places the residual just below the cut. Published work already suggests warm dust and possible unresolved multiplicity. |
| RX J2254.8+2414, Gaia DR3 2843198844497512448 | +0.377, 7.71 | TYC 2234-1665-1, −0.028 | All 17 W3 frames carry the uppercase optical-ghost flag. The [WISE flag definitions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) identify a potentially spurious measurement. |

**The HD 202410 companion** lies at 65.3 pc, 44.39″ from the primary, or about 2,905 au in projection. The residual corresponds to roughly 35% more W3 flux than the local photospheric estimate. The W2 − W3 residual is +0.316 mag. The median W3 excess in the first and second halves of the clean visit was +0.372 and +0.239 mag over 0.86 day. We excluded two lunar-masked frames. W4 has S/N 1.2 and gives only a catalogue limit. The star sits slightly above the field main sequence, in the opposite direction to the proposed dimming.

**TYC 8784-1182-1** belongs to a colour-matched pair at about 91.6 pc, separated by 78.93″ or 7,231 au. All 18 usable frames over 1.26 days exceed the baseline, with first and second half medians of +0.181 and +0.219 mag. W4 has S/N 4.6. [Cotten and Song](https://doi.org/10.3847/0067-0049/225/1/15) placed this exact object in their reserve list and fitted a 400 K dust component. [Parsons et al.](https://doi.org/10.1093/mnras/stw2143) independently selected it for ultraviolet excess consistent with a possible white dwarf companion. Both interpretations remain provisional. The two catalogue rows are recoverable with `literature.py`.

### Can neighbours mimic these excesses?

Neither of the two unflagged W3 outliers has a second Gaia DR3 entry within 15″. Their W3 core offsets from the propagated positions are 0.02″ and 0.41″ respectively, within the range of 30 brightness- and sky-matched controls each. [Legacy Survey DR10](https://www.legacysurvey.org/dr10/catalogs/) includes additional faint optical models at 4.78″ and 8.41″ from the Gaia positions. Assuming these neighbours are static gives 5.02″ and 8.32″ from the stars in 2010. Bright-star masks and noisy model fluxes make the nature of those neighbours uncertain.

We registered [unWISE](https://unwise.me/) W3 stamps on predicted positions and fitted two empirical point-source templates plus a tilted background. Each template was the median of 30 matched stamps normalized by catalogue W3 flux. We also assigned the entire apparent excess to the neighbour in synthetic control images and refitted each with the other 29 templates. The test allows negative fitted flux, avoiding an artificial positive floor. It uses a simplified displaced copy of the control image and does not model every possible background.

| At a fit radius of 5.5 WISE pixels | HD 202410 companion | TYC 8784-1182-1 |
|---|---:|---:|
| Fitted neighbour flux / catalogue W3 flux | 18.4% | 5.9% |
| Central 90% in synthetic displaced blends | 17.0–36.0% | 14.6–19.8% |
| Control blends with neighbour flux as low as observed | 2/30 | 0/30 |
| Recovered stellar Δ for radii of 4.5–6.5 pixels | +0.288 to +0.308 | +0.184 to +0.189 |

The HD 202410 companion retains appreciable W3 flux in this fit, but the neighbour estimate overlaps the displaced-blend controls. TYC's known neighbour appears too faint to explain the entire excess. The two flux coefficients are fitted separately and need not sum to the catalogue value. A closer coincident galaxy, an unresolved stellar companion or ordinary dust remains possible. An [IRSA image query](https://irsa.ipac.caltech.edu/ibe/sia.html) returned zero Spitzer archive rows within 0.003° of each outlier. The most useful discriminant would be a higher-resolution 10–20 μm measurement at a later epoch to separate a moving star from a fixed background source.

## What happened to the pairs?

* **HD 15407 A and B** were the only strong double in an exploratory pool of 1,066 pairs with relaxed quality, uniqueness and sky cuts. The system lies at Galactic latitude −4.64°. A has a [spectroscopically identified silica-rich debris disk](https://doi.org/10.1088/2041-8205/749/2/L29). B, only 21.27″ away, has diffraction-spike flags in all four bands, an extended-source flag and reduced fit χ² of 4.72 in W3 and 22.5 in W4. Its apparent excess is unreliable.
* **HD 13246 and CD−60 416** show +0.090 and +0.192 mag. [Moór et al.](https://doi.org/10.1088/0004-637X/700/1/L25) found a warm debris disk around the young primary. The secondary's W2 − W3 residual falls to +0.015 mag and Gaia flags variability.
* **LP 263-7 and LP 263-6** show +0.096 and +0.130 mag. Both are Gaia variables. Their W2 − W3 residuals are only +0.034 and +0.068 mag.
* **HD 70253 and BD+57 1136**, and **Gaia DR3 3863330336952269440 and 3863330336952269696**, pass the grey-dimming screen. Their respective differences in colour-corrected absolute G are 0.585 and 0.283 mag. All four W3 residuals are within 0.021 mag of zero.

## A real correlation with several ordinary explanations

Across 390 pairs the two W3 scores have Spearman ρ = 0.289, with a pair-bootstrap 95% interval of 0.191–0.377. No matched shuffle among 20,000 reached this value. The correlation persists among 345 pairs after removing both positive and negative tails (ρ = 0.248) and among the 189 pairs separated by at least 50″ (ρ = 0.295). It predominantly describes small deviations.

Among the same 97 colour twins with usable W2, residual correlations are 0.857 in absolute G, 0.592 in G − Ks, 0.463 in J − Ks, 0.378 in Ks − W3 and 0.129 in W2 − W3. The last interval spans −0.092 to +0.338. For all 106 twins, adjusting W3 scores using field relationships with absolute G residuals, G − J residuals and optical colour reduces ρ from 0.406 to 0.203 (−0.006 to +0.386).

As a sky control, 702 disjoint field pairs separated by 20–360″ with discrepant parallaxes give ρ = 0.086 (0.014–0.163). Within 120″ only 81 remain, giving 0.110 (−0.120 to +0.333). These are angular controls with different population and separation distributions. Together the checks show that the correlation lacks specificity to warm emission. Shared stellar properties, calibration and background could all contribute. Their separate contributions remain unresolved. These diagnostics are exploratory, with 2,000 pair bootstraps and no correction for multiple comparisons.

## Data and method

The [Gaia Catalogue of Nearby Stars](https://doi.org/10.1051/0004-6361/202039498) supplies 331,312 stars and 19,176 candidate system rows via [VizieR tables 1c and 3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/649/A6). The catalogue combines Gaia EDR3, 2MASS, CatWISE W1/W2 and AllWISE W3/W4. The formal binding flag uses astrometry. Common origin and ages have not been independently measured for the sample.

| Cumulative requirement | Pairs |
|---|---:|
| Formally bound, binary, outside Hyades and Coma lists | 15,655 |
| Separation ≥20″ and projected separation ≤20,000 au | 4,384 |
| Neither component repeated anywhere in the system list | 4,128 |
| Parallax ≥10 mas and parallax S/N ≥20 for both | 4,009 |
| Absolute Galactic latitude ≥15° | 2,939 |
| Astrometric quality, low white dwarf probability | 1,590 |
| Reliable optical colours | 1,321 |
| Ks between 4.5 and 11 with uncertainty ≤0.06 mag | 563 |
| W3 between 4 and 13 with uncertainty ≤0.12 mag | 469 |
| Dwarf locus and separate infrared matches | 390 |

The separation cut is over three [W3 resolution widths](https://irsa.ipac.caltech.edu/data/WISE/docs/release/Prelim/expsup/sec1_1.html). RUWE below 1.3, a low multi-peak fraction and a main-sequence cut reduce unresolved multiples. Latitude and distance reduce extinction. They cannot exclude local dust. Tangential speed is a rough population proxy. No explicit ages or three-dimensional extinction corrections were imposed.

The reference pool excludes every GCNS system member. For each target, 125 nearest neighbours among 36,380 training stars define median Ks − W3 at similar BP − RP, Ks, absolute Galactic and ecliptic latitudes and log tangential speed. The scale is the larger of 1.4826 times the median absolute deviation and the quadrature sum of the Ks error, W3 error and 0.02 mag. Require both Δ ≥0.20 mag and z = Δ / scale ≥3. This empirical score has non-Gaussian tails. Among 9,188 held-out stars, 33 pass and four pass the reversed cut. The diagnostic sky pairs use two-fold cross-prediction within the full field pool.

Twins differ by at most 0.25 mag in BP − RP. Grey dimming requires a component fainter by ≥0.25 mag in both G and Ks after removing colour dependence, with those shifts agreeing within 0.15 mag. The faint component must lie more than 0.2 mag below the G locus and the other less than 0.4 mag above it. This screen can miss extreme dimming, unusual colours and systems with little visible starlight.

For the 16 follow-up stars, `followup.py` propagates Gaia positions linearly to 2010.5 and 2000, then queries [AllWISE](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/328/allwise), [2MASS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/246/out), [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3) and [SIMBAD](https://simbad.cfa.harvard.edu/simbad/). AllWISE flags are checked on candidates. The population-wide counts use GCNS quality columns and can include artifacts. [WISE single-exposure measurements](https://doi.org/10.26131/IRSA141) use a 2.5″ cone, positive frame quality, no moving-object flag and no W3 artifact or lunar flag. Legacy Survey [AB offsets](https://www.legacysurvey.org/dr10/description/) are applied to the Tractor fluxes. No W4 upper limit enters a measured colour.

## Reproduction

Run in this directory with Python and NumPy, SciPy, pandas, requests, Astropy and Matplotlib installed. This run used Python 3.14.3 and those libraries at 2.4.4, 1.18.1, 3.1.2, 2.32.5, 8.0.3 and 3.11.2 respectively.

```sh
python fetch.py
python search.py
python controls.py
python followup.py
python centroids.py
python exposures.py
python legacy.py
python blends.py
python literature.py
python figure.py
python verify.py
```

The scripts reuse existing downloads under `data/`. Without the cache they fetch public data, including two Legacy Survey bricks of about 51 MB combined. Only the local subsets and original brick hashes are retained. The captured files are listed in [data.sha256](data.sha256). Use `python verify.py --snapshot` for the exact archived bytes. Timestamps, archive responses and catalogue revisions can change on a fresh download. Preserve Gaia identifiers as integers or strings.

The main numerical products are [pair scores](pair_scores.csv), [counts and shuffles](counts.json), [field and correlation controls](correlation_controls.json), [target positions](targets.csv), [exposure checks](exposure_summary.csv), [Tractor measurements](legacy.csv) and [blend tests](blend_summary.csv). The `in_primary` field marks the primary sample within the broader audit. Positive colour residuals mean redder than the local field. The subscripts 1 and 2 follow the GCNS primary and secondary ordering.
