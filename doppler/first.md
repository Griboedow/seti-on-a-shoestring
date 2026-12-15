# TOI-700 d, the first 62 nights

**None of the five selected emission wavelengths repeated at a significant level.** The first half of the 62-night sample produced a strong-looking peak among 72,677 grid positions. It disappeared when we applied the same circular track to 31 later nights.

The [early wavelengths](results/TOI-700_d_early.csv) were [committed before validation](https://github.com/Griboedow/seti-on-a-shoestring/commit/f09c021). The [time split](selection.csv) and [full design](protocol.md) cover a larger, ongoing study. The grid oversamples the instrumental resolution. The peak score is a sum of standardized, clipped responses divided by the square root of the number of contributing nights. It is not a calibrated Gaussian significance.

| Air wavelength (Å) | Early score | Later score | Later wavelength rank fraction | Later velocity permutation p |
|---:|---:|---:|---:|---:|
| 5362.336 | 4.70 | −0.35 | 0.652 | 0.637 |
| 5252.436 | 4.46 | −0.74 | 0.783 | 0.698 |
| 5144.171 | 4.00 | 0.14 | 0.459 | 0.623 |
| 6416.421 | 3.79 | −0.16 | 0.582 | 0.579 |
| 6360.654 | 3.67 | 1.32 | 0.100 | 0.105 |

These are wavelengths after removing the trial orbital velocity. A common systemic velocity is included in the labels. The [measured responses](results/TOI-700_d_late.csv) use the identical grid indices. The velocity permutations reassign midpoint velocities among nights 19,999 times. Each night's assumed line width remains fixed. Wavelength ranks use all eligible wavelength positions in the corresponding later stack, including the tested location. Correlated instrumental residuals can break exchangeability.

## What could the search recover?

We inserted resolution-limited lines with constant peak amplitude before exposure smearing. The amplitude is expressed relative to the local 256-pixel block median, which is an approximation to the stellar continuum. The synthetic spectra include the actual stellar features and noise. The test begins after resampling to a common wavelength grid.

| Injected peak | Above discovery threshold | Also passes later checks |
|---:|---:|---:|
| 0.2% | 0/20 | 0/20 |
| 0.5% | 0/20 | 0/20 |
| 1% | 1/20 | 0/20 |
| 2% | 7/20 | 5/20 |
| 5% | 18/20 | 17/20 |
| 10%, 20%, 50% | 20/20 each | 20/20 each |

The [injections](results/TOI-700_d_injections.csv) use separated wavelengths away from band edges and the same circular motion as the search. Each injected peak was allowed a ±3 km/s neighborhood in discovery and compared with the fifth-best unmodified early peak. The resulting location was fixed in validation. This approximates a series of single-line trials. The 160 artificial lines were inserted together. To qualify, both later p-values had to clear 0.05/65. This sensitivity applies only to the injected type of line. It cannot constrain intermittent, eccentric, drifting or much weaker emitters.

## Reproduction and data

Run `python replay.py "TOI-700 d" --inject` from this directory. A fresh run fetches about 326 MB and regenerates the early and late CSVs under the local scratch directory. Program hashes are recorded for the analysis that generated each split. The original Windows CSVs used CRLF line endings, which Git normalizes to LF. Replay compares the numerical scores and grid positions.

Based on observations collected at the European Southern Observatory under ESO programmes 1102.C-0339(A), 1102.C-0339(E) and 1102.C-0339(F). See the [ESO Science Archive](https://archive.eso.org/) and individual identifiers for the [early](results/TOI-700_d_early_nights.csv) and [late](results/TOI-700_d_late_nights.csv) data. We use orbital inputs from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), operated by Caltech under contract with NASA.
