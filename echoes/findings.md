# Do nearby stars repeat the shapes of their own flares?

**No fixed delay predicted a detectable copy in later TESS observations.** We selected 25 active fields, found enough sharp flare candidates for a two-epoch test in seven and compared 128 early windows with 189 later ones. The smallest one-sided validation p-value was 0.45145. An additional 109 windows from three fields also failed four follow-up predictions.

The test treats a star's unpredictable flares as a source of distinct optical pulses. A hypothetical repeater could return a fraction of each pulse with the same delay for years. A reflector at a nearly constant extra path length could do this too. We asked whether the short waveform of **each individual flare** predicts a second waveform at the same lag across observing seasons. A positive result would require further astrophysical and instrumental checks before any technological interpretation.

![Early and later matched responses at fixed delays, with simulated echo recovery](echo_check.png)

## What happened to the strongest patterns?

The [analysis plan](protocol.md) was written before inspecting the delay curves. The [four follow-up predictions](followup_plan.md) were picked after the first analysis and before examining additional sectors. Both are internal design notes. Neither was externally preregistered.

| Field | Delay chosen on early flares | Early / later windows | Early score | Later score | Later p |
|---|---:|---:|---:|---:|---:|
| SCR J0740−4257 | 62 min | 22 / 21 | 2.525 | −0.046 | 0.51220 |
| Wolf 47 | 66 min | 11 / 18 | 2.363 | 0.117 | 0.45145 |
| AP Col | 28 min | 13 / 38 | 2.339 | −0.204 | 0.58155 |
| V374 Peg | 106 min | 8 / 21 | 2.299 | −0.920 | 0.82095 |
| G 227−22 | 46 min | 23 / 60 | 2.273 | 0.043 | 0.48435 |
| Proxima Centauri | 92 min | 28 / 11 | 2.214 | −0.035 | 0.52095 |
| YZ CMi | 114 min | 23 / 20 | 1.719 | 0.106 | 0.45580 |

These are normalized sums of waveform responses. Their significance comes from resampling. Every [validation p-value](validation.csv) reached 1 after the planned correction across 25 fields. The strongest early result, SCR J0740−4257, had 18 of 22 raw responses above zero and an early search p of 0.248 after trying 51 delays. Only 10 of 21 later responses were positive.

An [exploratory scan](joint.csv) then looked for a delay with a large score in both epochs, maximizing the smaller of the two scores over seven fields and 51 delays. Each of 19,999 simulations repeated the entire maximization separately for each direction.

- **AP Col, +42 minutes** led the forward scan. Its early and later scores were 1.70 and 3.23, with a global p of 0.533. The 42-minute match in sectors 32 and 33 was also visible in uncorrected aperture flux. But substituting templates from other AP Col flares actually increased the mean weighted contrast from 0.905 to 1.016 on average (permutation p = 0.811). The evidence for copying a particular flare was weak. A possible second peak at +84 minutes in early data disappeared in both subsequent epochs.
- **Proxima Centauri, −92 minutes** led the control scan, with scores of 2.32 and 2.92. The global p was 0.0341 within that direction and 0.0681 after counting both directions. The matched feature would precede the selected flare. This ordering rules out a simple reflection of that flare. The 130-minute trigger exclusion also makes earlier strong pulses less likely in these windows. The negative-lag scan is an imperfect control.

### A third epoch

The [additional data](additional_products.csv) cover nine new star-sector pairs. TESSCut also returned sectors 107 for AP Col and 89 for SCR J0740−4257 without a matching short-cadence product in the queried archive. Counts below reuse the same 40 Proxima flares for the two signs.

| Frozen prediction | New sectors | Windows | Score | One-sided p | Four-test p |
|---|---|---:|---:|---:|---:|
| AP Col +42 min | 87, 98, 108, 109 | 59 | −0.409 | 0.65485 | 1 |
| SCR J0740−4257 +62 min | 88 | 10 | 0.325 | 0.37610 | 1 |
| Proxima Centauri +92 min | 99–102 | 40 | 0.543 | 0.30240 | 1 |
| Proxima Centauri −92 min | 99–102 | 40 | 1.009 | 0.15635 | 0.6254 |

The [new two-minute results](additional_check.csv) stayed unconvincing when whole sectors shared a random lag rotation. This was a low-resolution diagnostic, especially for the single sector of SCR J0740−4257. AP Col's response changed sign across the new sectors. For Proxima at −92 minutes the new background score of 1.90 exceeded the stellar score of 1.01. This alone cannot establish an instrumental origin. See [per-sector scores](by_sector.csv), [channel checks](persistence.csv) and [template permutations](specificity.csv).

The [20-second check](fast_check.csv) uses the **same exposures** as the two-minute products for overlapping times. In the already selected AP Col data the 16 usable short-cadence windows gave a nominal p of 0.0265 at +42 minutes. In the new sectors 50 usable windows gave 0.768. For Proxima at −92 minutes the new 39 windows gave 0.437. These values are descriptive. A complete-window requirement left no usable 20-second series, so this supplementary check used at least 43 of 49 paired good samples at each of the 17 comparison positions in the chosen band. Fits used the common valid points without interpolation. The epoch was tied to the nearest valid 20-second sample within 15 seconds of the original peak.

## Sample and statistic

1. Start with the survey of M dwarfs within 10 parsecs by [Galletta et al. (2025)](https://doi.org/10.1051/0004-6361/202453149) and its [VizieR tables](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/698/A180). Of 127 stars with records in sectors 1–26 and 27–76, 28 had at least 50 reported early flares. Discard three fields within 60 arcseconds of a more active early target to reduce duplicate apertures. The closest [TIC v8.2](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=IV/39/tic82) entries were all within 0.24 arcseconds. Where needed, use an alternate identifier within 1 arcsecond with similar proper motion. [Targets](targets.csv) and [products](products.csv) record these choices.
2. Select at most six evenly spaced available sectors per epoch and field. The first 141 [TESS SPOC](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) light curves contained 2,284,793 finite, quality-zero two-minute samples in both corrected and simple aperture flux. An additional 159,477 samples brought the total to 2,444,270. Stellar assignments remain subject to aperture blending.
3. Require continuous clean coverage for 128 minutes on each side. Estimate noise per sector and channel by the robust dispersion of adjacent differences divided by the square root of two. Select local peaks at least eight noise units above the pre-flare baseline, with a rise of five units over four minutes and a next point at least three units above baseline. The central residual after a local quadratic fit must exceed three units in corrected flux and two in aperture flux. Keep the earliest accepted candidate in 130 minutes. This yielded [522 initial](events.csv) and [109 additional](additional_events.csv) windows. These are algorithmic candidates and can include artifacts or non-flare variability.
4. Require at least eight candidates on five days in each initial epoch. This left seven fields and 317 windows for the primary test. Eligibility uses later event availability. Only the early responses select the lag. Detrend each nine-point primary with a quadratic fit, divide by its residual norm and take a dot product with the flux around each trial delay from 20 to 120 minutes in two-minute steps. The template is orthogonal to any local quadratic trend. Clip each response to ±4 noise units and weight by the factor `sqrt(primary_norm / 8)`, bounded between 1 and 2.5.
5. Center each event's responses within three contiguous bands of 17 lags. Sum by sector and integer barycentric day. Normalize each band by the square root of the sum of daily mean-square contributions. The early maximum sets a single lag for each field. In the later epoch compare that lag with 19,999 random rotations within its band, sharing the rotation across all events in each day. The upper-tail estimate adds one to the exceedances and to the number of draws. The criterion was p × 25 < 0.05. [Stacked responses](stacks.csv) give the aggregate curves. [Event responses](individual.csv) and [diagnostics](diagnostics.csv) provide influence and channel checks.

The rotations preserve short-range correlations within a daily response curve up to the circular boundary. They assume exchangeable lag positions and do not simulate a physical light curve. Red noise, variation of the flare tail across a band and shared spacecraft systematics can violate that assumption. [Magnetically triggered secondary flares](https://arxiv.org/abs/2602.20311) and [quasi-periodic pulsations](https://arxiv.org/abs/2506.22131) can also produce repeated structure. Comparing the correct primary to permuted templates tests waveform specificity. Similar intrinsic flare profiles and the small number of samples limit its power. The available data do not establish which process produced any particular peak.

## What could the search detect?

We injected the measured positive core of each primary, with a decaying tail, into its own later window. Each trial used one delay and one amplitude ratio for every accepted flare of a field in both epochs. We repeated the lag search and validation, requiring the correct on-grid delay or one of the two nearest bins for a midpoint injection, plus adjusted p below 0.05.

| Copy amplitude relative to flare | On two-minute grid | One minute off grid |
|---|---:|---:|
| 0.1% | 0 / 357 | 0 / 350 |
| 0.3% | 0 / 357 | 0 / 350 |
| 1% | 3 / 357 | 0 / 350 |
| 3% | 183 / 357 | 61 / 350 |
| 10% | 356 / 357 | 313 / 350 |

The [recovery fractions](recovery.csv) describe a grid of scenarios with extensive reuse of the same data. The 357 and 350 cases are seven fields times 51 exact or 50 intermediate lags. Midpoint pulses use linear interpolation. Injection occurs after event selection, with fixed primary shapes and noise estimates. This favors persistent, shape-preserving echoes and omits missed triggers, intermittent operation, variable delays and aperture losses. These fractions cannot set a population upper limit. Even a persistent copy at 1% of the flare amplitude would usually escape detection.

### Reflection geometry

For scattering with negligible processing time, an extra light path cannot exceed twice the instantaneous star–reflector separation. At 20 and 120 minutes, the minimum separations are about 1.20 and 7.21 au. As a scale estimate, isotropic illumination of a Jupiter-radius body at 1.20 au with geometric albedo one gives a full-phase copy fraction of about 1.6 × 10⁻⁷ from `(R/r)²`. A disk, directional scattering, anisotropic flares or an active emitter can behave differently. [Planetary light echoes](https://arxiv.org/abs/1808.07029), [other re-emission mechanisms](https://arxiv.org/abs/1801.01144) and [disk scattering](https://arxiv.org/abs/2505.08921) are established natural hypotheses.

The [NASA Exoplanet Archive query](planet_query.txt) matched 14 planet entries by TIC or within 30 arcseconds, with reported semimajor axes for 12. The [geometric bounds](planet_delays.csv) for [Proxima b](https://exoplanetarchive.ipac.caltech.edu/overview/proxima%20centauri%20b) and Proxima d are only 48 and 29 seconds for circular orbits. HD 95735 c and GJ 687 c could reach roughly 55 and 27 minutes at their reported eccentricities in favorable geometry. Their fields yielded zero and three usable sharp events respectively. An orbital-phase test was therefore infeasible in this sample. The fixed-delay search has little sensitivity to normal planet reflections or changing orbital paths.

## Reproduce the analysis

Run these commands from this directory in a Python environment with NumPy, pandas, requests, Astropy and Matplotlib installed. Reference versions were Python 3.14.3, NumPy 2.4.4, pandas 3.1.2, requests 2.32.5, Astropy 8.0.3 and Matplotlib 3.11.2.

```sh
python replay.py
```

The replay uses the saved [main](manifest.csv), [additional](additional_manifest.csv), [fast](fast_manifest.csv) and [additional fast](fast_additional_manifest.csv) manifests. On a fresh checkout it fetches 166 public FITS products from the [MAST TESS archive](https://archive.stsci.edu/missions-and-data/tess) via its public S3 mirror, about 488 MB total. It checks SHA-256 values on download and uses the recorded hashes when reusing local compressed arrays in the ignored `cache/` directory. It regenerates the analysis tables and figure, then runs [numerical and snapshot checks](checks.py). After replay, `python checks.py` reruns those checks alone.

The archived catalog slices and [source hashes](source.json) allow inspection of the original selection. To rebuild the inputs from live services in a separate clean copy, run `sources.py`, `targets.py`, `geometry.py`, `get_data.py`, `extract.py`, `analysis.py`, `joint.py`, `followup_data.py`, `followup.py` and `fast.py` in that order. Then use `python replay.py` to run the full downstream analysis. Catalog updates, changed FITS files or new products may change the results and fail the snapshot-specific assertions. The [saved TESSCut responses](footprints.json) document the follow-up selection through sector 109.
