# Does HD 202410 B really fade?

**Most of the apparent fading disappears when the star is allowed to move.** A field calibration and a simple model for overlap between two fitted sources predict the behaviour of an independently processed WISE catalogue. The test uses the same exposures twice. It cannot establish persistence at 12 μm.

![Neighbour flux and apparent fading in two independent reductions of the same WISE data](motion.png)

The [predictions](motion_plan.md) were published in commit `4494eeb` after inspecting the [Legacy DR10 series](legacy_epochs.csv) and before retrieving any [unTimely measurements](independent_epochs.csv). Results below use the 16 matched sky passes in each band, from 2010 May through 2020 October. There is a gap after the two passes in 2010. The comparison is the median of the last four divided by the median of the first two, minus one.

| Test | W1, 3.4 μm | W2, 4.6 μm |
|---|---:|---:|
| Raw Legacy stellar change | −7.87% | −9.39% |
| Legacy stellar change after field correction | −4.15% | −5.37% |
| Legacy with overlap correction | −1.78% | −2.06% |
| unTimely after field correction, predicted within ±4% | −2.07% | −1.82% |
| RMS difference from unTimely, stellar term alone | 1.58% | 1.34% |
| RMS difference including the predicted template overlap | 1.09% | 0.32% |
| Positional RMS about a stationary point, arcseconds | 0.194 | 0.193 |
| Positional RMS about Gaia motion, arcseconds | 0.035 | 0.029 |

All three predictions hold in both bands. The [full results](motion_summary.csv) include two smaller reference sets, the eight and five closest in flux. All six combinations also satisfy the tests. The 11% decline mentioned in the prediction used just the first and last individual points. The prespecified medians reduce the influence of those endpoints.

## What changed in the fit

The [Legacy DR10 catalogue](https://www.legacysurvey.org/dr10/files/) fits optical positions to time-resolved unWISE images. The [DR10.0.1 code](https://github.com/legacysurvey/legacypipe/blob/DR10.0.1/py/legacypipe/runbrick.py#L2309-L2382) passes the same source list to successive epochs and uses [pixelized PSFs](https://github.com/legacysurvey/legacypipe/blob/DR10.0.1/py/legacypipe/unwise.py#L250-L290). The southern source is 4.78″ away at 2016, closer than the width of the WISE beam. A moving source near two fixed templates can raise one coefficient as the other falls. A [Gaussian approximation](motion_plan.md) gives fractional increases of 0.776% and 0.792% per year in the fitted neighbour light. The actual uncorrected increases are 0.650% and 0.840% per year. Their signs and scales motivated the held-out test.

For Gaussian templates of equal width and uniform weights, the projection of the two-source fit onto the stellar template is the stellar coefficient plus ρ times the neighbour coefficient. Here ρ is 0.427 or 0.461. Simply adding the whole neighbour gives RMS discrepancies of 1.49% and 1.34% and a small apparent brightening. This calculation illustrates a possible bias. It cannot reproduce the detailed pipeline, and it does not determine the true flux of the neighbour.

The [unTimely catalogue](https://doi.org/10.26131/IRSA580) fitted each sky pass separately with freely located sources. We used [tile 3188m288](https://portal.nersc.gov/cfs/cosmo/data/unwise/neo7/untimely-catalog/318/3188m288/). We propagated Gaia proper motion and parallax using the Earth position and the median tile epoch. The nearest unTimely source for B is always within 0.34″ of the prediction. The second nearest is always beyond 12″. The positional test subtracts the median control offset per epoch and fits a constant two-dimensional origin under either hypothesis.

## Is the smaller residual unusual?

* The main calculation uses 17 PSF sources from the same [Legacy brick](https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/318/tractor-3189m285.fits) with Gaia identifiers, W1 flux between 750 and 20,000 AB nanomaggies and Legacy fractional contamination below 0.03 in both bands. Positive unTimely flux, separation below 1.5″, quality factor above 0.7 and at least five contributing frames retain all sources at all visits. Per-epoch corrections use the median of the controls' fluxes relative to each star's own median, separately in each reduction and band. The [epoch table](motion_epochs.csv) preserves these factors.
* In the two scan directions separately, the last two passes versus the first give −3.27% and −0.58% in W1, −1.70% and −1.77% in W2. The overlap model improves agreement in both directions. The W1 change is larger in absolute value than all [17 leave-one-out comparisons](motion_controls.csv). In W2 two controls change more. Most of these stars are fainter than B.
* **Exploratory wider comparison.** Across the full tile we find 114 clean, isolated sources within a factor two of B in median flux in both bands. With these references the [changes](tile_tests.csv) are −0.93% and −0.91%. Fifteen and 23 controls respectively fade at least as much. For the 36 controls within a factor 1.4, the changes are −0.85% and −0.72%. The alternative local-background and neighbour-subtracted flux estimators give similar answers.
* A [joint dip](tile_epochs.csv) of about 2% is visible near 2016 and 2019. For each object take the lowest value across epochs of the brighter of its two normalized bands. Six of 114 controls have a dip at least as deep under this criterion. None of the 36 closer brightness matches do. Field correction changes the amplitudes. Photometric stability at the percent level remains unresolved.

The wider test matches all epochs within 2.5″ of each first-pass W1 detection and requires clean central flags, quality above 0.95, fractional own flux above 0.97 and at least five exposures in both bands at every visit. The full-tile comparisons are brightness controls, with no parallax requirement. B is redder than most of them and close to a bright primary. The rank comparisons were chosen after inspecting the time series and do not give calibrated probabilities. [Meisner et al.](https://doi.org/10.3847/1538-3881/aca2ab) describe epoch and astrometry corrections, including an offset in the first sky pass.

## Reproduce

Run in this directory using the repository Python environment. The first script retrieves the Legacy brick and 32 [hashed catalogue files](epoch_inputs.csv). The wider test also uses those files. The main test can be repeated offline with `python motion.py` from the saved subsets.

```sh
python motion_data.py
python motion.py
python motion_field.py
python motion_figure.py
```

The [next check](w2.md) uses additional Gaia controls and deep W2 pixels to ask how bright a stationary source could be. It is exploratory.
