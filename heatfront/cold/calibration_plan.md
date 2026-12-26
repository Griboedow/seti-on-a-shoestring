# Check response to real compact sources

The first five high-latitude comparison sources all clear the five-scale cut but amplitudes run from half to three times the catalog detection flux. They were selected on brightness and association across bands, without measuring shape. I checked the repository, the [PCCS2 methods](https://arxiv.org/abs/1507.02058) and [available source parameters](https://doi.org/10.26093/cds/vizier.35940026). Disturbed backgrounds and extended emission matter. Before retrieving morphology and alternative flux columns, specify these sensitivity checks.

* Compare all five amplitudes with the PSF and aperture measurements. Report Gaussian widths. At all additional positions within 75′ of any of our fields, select PCCS2 entries above 1 Jy, |b| > 25°, with effective width between 0.8 and 1.2 times 5′ and PSF flux within 25% of detection flux. Use all such sources in each band separately. No new map downloads are needed. Compare the same estimator to catalog PSF flux. This is a response check on overlapping survey images.
* As a separate sensitivity test against the worst observed amplitude loss, keep only half of the source flux instead of three quarters. Retain the conservative upper envelopes and interleaved injection tests of the [bandpass check](response_plan.md). Keep the original result visible.

## Width check

The added selection was empty. On checking [the catalog paper §4](https://arxiv.org/abs/1507.02058), the specified extension measure is the geometric mean of the two ellipse widths. The sample VizieR schema record at 545 GHz lists axes 5.0344′ and 4.8497′ but GauFWHMEff = 27.426054. The latter is not their geometric mean. Retain the original values and apply the same selection to √(GauSemi1 × GauSemi2), using both widths as FWHM as labeled in the metadata.

Since the existing fields may not contain enough sources, add up to 15 more PCCS2 positions per band from that revised selection in the full high-latitude sky. Choose evenly spaced indices in the order returned after sorting by name. Use each source's detection coordinates at the tested frequency. Use only its own map for comparison. These are exploratory calibrations. Selection on agreement of two flux estimates favors uncomplicated sources.
