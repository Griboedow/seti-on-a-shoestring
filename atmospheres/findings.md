# Does K2-18 b reproduce the same sulfur signature across JWST visits?

**The signal that repeats is broad absorption near 3.3 μm. The data do not establish dimethyl sulfide (DMS) or life.** In two additional NIRSpec transits, an atmosphere model containing methane and other common gases predicts the 3.3 μm region well enough to recover its broad shape. Adding a DMS template leaves a response of only +0.51 standard errors with one reduction and −1.31 with another. The more distinctive DMS band around 9.7 μm reaches less than one positive standard error in every reduction of the original MIRI transit.

![The short and long MIRI responses vary with data reduction. The later NIRSpec visits recover broad absorption at 3.3 microns and give a weak residual DMS response.](spectral_check.png)

## Why test the weakest band?

A spectrum with a single bump can fit several molecules. We asked whether **each of three separated parts of a laboratory DMS spectrum** had a positive counterpart in the data. The test allows a different amplitude, offset and slope in each region. It also checks how much changes when the same photons are processed differently. The [initial design](protocol.md) and [follow-up design](visits_plan.md) document the sequence of this exploratory analysis. The published claims and examples of the data were already known.

### What first looked promising

In the reference combination, the actual DMS wavelengths ranked **first among 121 alignments** by the strength of the weakest region. The templates were stretched by −6% to +6% in 0.1% increments. The advantage was small. The weakest score was 0.937 at the true wavelengths and 0.931 at +0.1%. These alignments are highly correlated.

That first-place result survived in **only 1 of 52** combinations of the four original NIRSpec reductions and 13 MIRI reductions or binnings. When the original NIRSpec observations were replaced with two later visits, the true wavelengths ranked first in **0 of 26** combinations. With the original JExoRES MIRI data, the two new NIRSpec reductions gave ranks of 6 and 100. The combinations share data and provide a stability check. See the [alignment table](alignment_ranks.csv) and [shifted responses](wavelength_controls.csv).

| Reference interval | Bins | Fitted DMS coefficient ± standard error | Score | One-sided p |
|---|---:|---:|---:|---:|
| NIRSpec 3.15–3.60 μm, exoTEDRF | 27 | 13.9 ± 14.5 | 0.96 | 0.170 |
| MIRI 6.10–8.40 μm, JExoRES | 10 | 98.9 ± 51.0 | 1.94 | 0.026 |
| MIRI 8.40–10.50 μm, JExoRES | 10 | 174.9 ± 186.6 | 0.94 | 0.174 |

Coefficients are parts per million (ppm) of transit depth per unit of a dimensionless shape proxy. They have no direct abundance interpretation. The score is the coefficient divided by its estimated standard error.

- The planned requirement was a positive signal in **all three** regions. The largest one-sided p-value gives the conjunction test, **p = 0.174** in the reference case. None of the 52 combinations passed 0.05. This test remains conservative if the bands are dependent, provided each individual p-value is valid. The errors here are approximate.
- A single common amplitude fit gave 21.1 ± 13.9 ppm per template unit. From the shorter two regions the prediction was 20.2 ± 14.0. The independent wavelength region at 8.40–10.50 μm was too noisy to challenge that prediction, with a difference of 0.83 combined standard errors. Its weak response cannot exclude a real faint band.
- In the short MIRI region, ethylene gave a stronger match than DMS (2.22 versus 1.94 standard errors). Ethane gave 1.69. Including both hydrocarbon templates alongside DMS reduced the latter to 0.21. This degeneracy also prevents a unique hydrocarbon identification.
- Across MIRI versions, the short-band score varied from −0.80 to +2.57 and the long-band score from −1.28 to +0.94. Stevenson pixel shift 5 had the strongest short-band score, which fell to 0.37 after deleting one bin. Its long-band score was −0.61.

See [local fits](fits.csv), [prediction comparisons](predictions.csv), [per-bin weights](reference_bins.csv) and [deletion diagnostics](influence.csv).

## Independent NIRSpec visits

The initial near-infrared fit had χ² = 46.6 for 23 degrees of freedom (p ≈ 0.002). A methane template digitized from a laboratory plot could not reproduce the detailed near-infrared spectrum. We therefore specified a follow-up that replaced the methane nuisance template with a free multiple of a published **DMS-free atmospheric spectrum**. The SCARLET model from [Luque et al.](https://arxiv.org/abs/2505.13407) includes methane, carbon dioxide, water, ammonia, hydrogen cyanide and carbon monoxide. Its wavelength dependence was determined from earlier observations.

We used the [Hu et al. per-visit spectra](https://doi.org/10.17605/OSF.IO/HPU8G). The original G395H visit C1 was on 20 January 2023. C2 and C3 were on 28 May and 12 December 2024, respectively, in a different observing program. Each provides 112 native 0.004 μm bins in the selected DMS interval. We fitted an offset, a slope, the atmospheric spectrum and DMS simultaneously in each visit and combined only C2 and C3 by inverse variance. Both pipelines process the same exposures.

| G395H data reduction | C1 DMS score | C2 | C3 | C2 + C3 coefficient | C2 + C3 score |
|---|---:|---:|---:|---:|---:|
| Eureka! | +0.65 | +1.02 | −0.30 | +3.7 ± 7.2 | +0.51 |
| exoTEDRF | +2.14 | −0.38 | −1.55 | −12.0 ± 9.2 | −1.31 |

The primary held-out Eureka! p-value was 0.306. The strongest original per-visit result changed sign in both subsequent exoTEDRF visits. The new Eureka! fits still had elevated scatter (χ² = 173 and 151 for 108 degrees of freedom each). Inflating each uncertainty by the larger of one and the square root of reduced χ² brought the combined score to +0.36. Explicitly modeling short-range covariance gave +0.59. Replacing the baseline with the other published SCARLET reduction gave +0.53. Adding hydrocarbon nuisance terms gave +1.55 with Eureka! and −0.19 with exoTEDRF. See the [visit fits](visit_fits.csv) and [held-out tests](held_out.csv).

### What the same observations did recover

A direct [local band contrast](band_controls.csv) found a deeper transit across 3.20–3.45 μm in both new visits. The [combined excess](paired_controls.csv) over a local linear baseline was 36.3 ± 9.9 ppm with Eureka! and 28.0 ± 12.6 ppm with exoTEDRF. We then asked how well the DMS-free atmosphere predicted the shape of the entire region. The following cross-visit template checks were exploratory.

| Model interval | New visits | Eureka! fitted scale | exoTEDRF fitted scale |
|---|---|---:|---:|
| 2.95–3.65 μm, including the methane band | C2 + C3 | 1.20 ± 0.30 | 1.18 ± 0.39 |
| 3.95–4.70 μm, including the CO₂ band | C2 + C3 | 1.44 ± 0.60 | 1.15 ± 0.75 |
| 2.27–2.67 μm, weaker methane region | B1 + B2 | 0.16 ± 0.71 | 0.42 ± 0.89 |

A scale of one means the fitted structure has the original model amplitude after removing a local continuum. B1 and B2 were separate G235H visits on 18 January 2024 and 14 January 2025. The 3.3 μm region was the clearest repeatable pattern. Under 19,999 random sign changes of contiguous five-channel blocks of continuum residuals, the nominal p-values were 0.00060 and 0.00575 for the two reductions. With ten-channel blocks they were 0.00260 and 0.0130. Block signs assume symmetric residuals and independence between blocks. These exploratory values have no correction for the various regions and models inspected.

Allowing an extra free step across the broad 3.20–3.45 μm band reduced the remaining shape scores from 3.99 to 1.81 and from 3.06 to 2.12. The broad rise carries much of the information. The 4.3 μm check was weaker, and the 2.3 μm check was inconclusive. The [model transfer results](atmosphere_transfer.csv) and [wavelength shifts](atmosphere_shifts.csv) support a reproducible broad spectral feature. A multi-gas fit cannot establish which individual gas caused it.

## Controls, power and interpretation

**Noise and selection.** Under an idealized null with zero signal everywhere, 0.53% of 50,000 Gaussian simulations reached the observed weakest score at the fixed alignment. Allowing the strongest of 121 alignments increased that fraction to 6.99%, or 7.18% with correlated noise. This [exploratory maximum test](alignment_null.csv) asks whether pure noise can produce such a match anywhere. It differs from the primary conjunction test, which allows actual absorption in some bands. The latter is more relevant when several common gases are present. The scan does not account for all prior choices of molecule, pipeline or wavelength interval.

A different control rotated each region's standardized nuisance-only residuals along the wavelength axis. The [common-amplitude rotation p](rotations.csv) was 0.0195 for the initial combination and 0.267 for the new visits. This check is particularly sensitive to the original poorly fit NIRSpec region. The original shifted distribution had a standard deviation of just 0.79 in nominal error units. Circular wavelength shifts cannot reproduce an atmosphere's actual spectral correlations. We give more weight to replication on new transits.

**Sensitivity.** We projected synthetic DMS signals and Gaussian noise through the same linear fits, checked by direct injections into the observed binned spectra. A coefficient of 20 corresponds to about 58–60 ppm at the strongest sampled peak before continuum removal. With independent errors, 50,000 trials recovered this signal in only **0.28%** of three-region conjunction tests. The two new near-infrared visits alone recovered it in **87%** of pooled one-sided tests at the nominal 5% threshold. Their sensitivity depends on an accurate template and noise model. Ignoring short-range covariance in a correlated-noise simulation raised the latter false-positive rate from 5.0% to 14.0%. The [recovery grid](recovery.csv) is conditional on the adopted shape. It provides no physical abundance bound.

**Stellar and instrumental alternatives.** A toy star with a 3,500 K photosphere and 10% unocculted coverage at 2,500, 3,000 or 4,000 K caused a [DMS bias](stellar.csv) below 0.005 standard errors after the local continuum fits. This tests smooth blackbody color only. Real stellar molecular lines, changing active regions and detector systematics remain possible. We excluded MIRI bin centers at or beyond 10.5 μm and below 6.1 μm, varied bin placement, compared pipelines, removed individual bins and tested correlated errors. The single MIRI epoch of 25 April 2024 still limits this investigation.

**Biological meaning.** Close spectral matches would require physical retrievals and further transits. DMS can be produced without life, as illustrated by its [interstellar detection](https://doi.org/10.3847/2041-8213/adafa7). That observation does not determine the chemistry of K2-18 b. This study tests a fixed DMS shape. It cannot rule out dimethyl disulfide, mixtures, different temperatures or a much weaker signal. It makes no determination of surface conditions, habitability or technological activity.

## Data and method

- [Madhusudhan et al.](https://arxiv.org/abs/2504.12267) provide the two [original MIRI reductions](https://osf.io/gmhw3/), JExoRES and JexoPipe. Their published atmospheric retrieval and the local shape check here test different hypotheses.
- [Luque et al.](https://arxiv.org/abs/2505.13407) provide [spectra and SCARLET models](https://doi.org/10.5281/zenodo.15685551). We use the public exoTEDRF, SPARTA and Eureka! reductions and the median exoTEDRF and SPARTA baseline models. The models are interpolated linearly and integrated across each bin. Their native grid is coarser than the later G395H spectra.
- [Stevenson et al.](https://arxiv.org/abs/2508.05961) provide [VizieR tables for figures 4 and 5](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/170/257), including eight choices for the MIRI bin origin. Some tabulated coordinates and depths are rounded.
- [Hu et al., Table 1](https://arxiv.org/html/2507.12622v1#S2) identify the dates and programs of the [individual observations](https://doi.org/10.17605/OSF.IO/HPU8G). The 2023 G395H spectra overlap the original data. The GO 2372 observations provide four additional visits, two per grating.
- The [University of Washington VPL atlas](https://vpl.astro.washington.edu/spectra/allmoleculeslist.htm) displays gas-phase PNNL plots for [DMS](https://vpl.astro.washington.edu/spectra/dmspnnlimagesmicrons.htm), [methane](https://vpl.astro.washington.edu/spectra/ch4pnnlimagesmicrons.htm), [ethane](https://vpl.astro.washington.edu/spectra/c2h6pnnlimagesmicrons.htm) and [ethylene](https://vpl.astro.washington.edu/spectra/c2h4pnnlimagesmicrons.htm). [lab.py](lab.py) calibrates each graph from axis ticks and reads the median trace pixel in each column. It sets the cross-section proxy to zero outside the plotted intervals. Unresolved line areas, vertical clipping, JPEG precision and missing weak features limit this approximation. Alternative upper and lower traces test its sensitivity.
- We average the asymmetric error magnitudes and convert transit depths to ppm. With cross section σ expressed in 10⁻²¹ cm² per molecule, the nominal template is the bin average of `log(1 + σ/10)`. The divisor is an analyst choice. Changing it to 1 or 100 tests saturation sensitivity. All local amplitudes are signed. The correlated-error alternative adds a 50% exponential covariance component with a decay length of two median channel spacings, preserving the measured diagonal. No measured full covariance matrix was available for these tests.

## Reproduction

Run `python replay.py` from this directory. Dependencies are NumPy, pandas, SciPy, requests, Pillow and Matplotlib. The reference run used Python 3.14.3 and package versions 2.4.4, 3.1.2, 1.18.1, 2.32.5, 13.0.0 and 3.11.2, respectively.

The [input manifest](sources.json) records public URLs, selected archive members and SHA-256 checksums. The replay downloads about 0.9 MB plus service headers. It reads only selected byte ranges of the large Zenodo ZIP and checks extracted members by CRC. VizieR checksums cover normalized table data excluding the time-dependent server metadata. The 1,083 original measurements and 4,590 per-visit measurements include overlapping products. They are never treated as that many independent observations.

Source files and temporary directories stay under the ignored `cache/` directory. A fresh-cache run reproduced all saved analysis CSVs byte for byte. The final [checks](checks.py) validate units, bin integration, laboratory peaks, continuum rejection, direct injections, visit separation, controls and saved results. Run `python checks.py` alone after replay to repeat the checks. The `--snapshot` option of `acquire.py` replaces source checksums and is intended only for deliberate input updates.
