# LHS 1817 moved. Did it leave an infrared source behind?

**A steady, compact background source with the proposed warm spectrum fails a spatial test.** At the 2010 position of this nearby binary, SPHEREx measures a median of **+0.11 mJy** near 4.7 μm after subtracting the local control. The model predicts **4.39 mJy**. Fitting one more neighbour reduces the residual to +0.06 mJy.

The question matters because [WISE found more infrared light than expected](../shortwave/hosts/findings.md) along this line of sight. In 2010, a distant galaxy behind the system could have looked like part of the binary. Sixteen years of proper motion separate the two locations by 13.4 arcseconds. The test only works for a background object bright enough in the SPHEREx bands. **The origin of the 12 and 22 μm excess remains open.** SPHEREx stops well short of those wavelengths.

![Positions, residual flux at the old sky location, and the orbital light curve](motion.png)

## Two predictions for a fixed source

The [test design](protocol.md) specifies how to fit a source at the old position while fitting the much brighter moving star. We tied the normalization to the [2010 W3 excess](../shortwave/hosts/findings.md), using W3 magnitudes of 7.437 observed and 7.711 predicted from comparison stars. We integrated the Planck spectrum and a Vega reference through the published W3 photon response. We evaluated each prediction at the wavelength of each accepted SPHEREx image. The 582 K model comes from the WISE colours. A 400 K comparison illustrates the importance of temperature. Neither was scaled to the new measurements.

| Detector | Wavelengths (μm) | Images used | Fixed source, raw (mJy) | After control (mJy) | Predicted 582 K (mJy) | Predicted 400 K (mJy) |
|---|---|---|---:|---:|---:|---:|
| D5 | 3.82–4.43 | 67 of 74 | +0.061 | −0.008 | 3.12 | 0.60 |
| D6 | 4.42–5.00 | 64 of 69 | +0.295 | +0.112 | 4.39 | 1.16 |

These are separate medians. In each image the control is the median of 15 fits at the same distance from the star, rotated in steps of 22.5°. The signed differential flux allows a negative residual. The [full results](spatial.csv) include the per-season breakdown and counts of observing groups.

### Is the small positive D6 residual real?

The old position ranked first among the 16 angles for median D6 flux divided by stellar flux. The next highest angle gave 0.233% against 0.238% at the old position. The direction ranked eleventh, seventh and first in the individual seasons. Their differential medians were −0.047, +0.040 and +0.225 mJy, respectively. The last season, from Quick Release 3, comprises only six groups of measurements. Sky position, detector response and observing date can be correlated.

- Allowing the faint flagged AllWISE neighbour an independent flux reduces the rank to fourth and the D6 differential median to +0.064 mJy. The D5 value becomes −0.017 mJy.
- A 5 × 5 grid of offsets spanning ±0.64 detector pixel along and across the displacement gives a maximum median raw D6 fraction of 0.293%. The grid uses the same centroid solution. A source farther away, extended, or blended with another fitted object might evade this check.
- Requiring 97% of both point spread functions on unmasked pixels and tighter residual and centroid cuts leaves 62 D6 and 65 D5 images. Changes to the differential medians are below 0.001 mJy. See the [sensitivity tests](position_checks.csv).
- Adding a point source worth 3.4% of the star at the old position and repeating the fit recovers a median 99.98% of the added D6 flux. This uses the fitted instrumental profile and the original variances. It checks separation and fitting losses under that model. It cannot detect an error shared by the simulated and fitted profiles. Recovery between 85% and 115% is itself an acceptance condition.

The D6 residual is small even compared with the cooler prediction. We cannot exclude a much colder object, a spectrum with strong features, a variable source or a change in the binary itself. The [independent 2008 Spitzer observation](../longwave/findings.md) also makes a time-independent interpretation worth questioning. An associated dust source is plausible. This test provides no evidence for technology.

## Was the 2010 modulation still there?

A [separate prediction](phase_plan.md) takes the [WISE W2 modulation](../phase/findings.md) and fixes its maximum at orbital phase 0.95. We use the [Winters et al. orbital ephemeris](https://arxiv.org/pdf/2004.11225#page=15) with period 0.30992678 d. W2 and D6 overlap in wavelength but have different responses. Approximate barycentric times and the measured fluxes are [available per exposure](phase_inputs.csv).

| Measurement | Fitted semi-amplitude | Descriptive standard error |
|---|---:|---:|
| D6 binary, channel and season offsets | +0.26% | 0.32% |
| D6 binary, smooth spectrum per season | −0.12% | 0.36% |
| D6 western neighbour, channel and season offsets | +0.37% | 0.41% |
| D6 binary divided by neighbour, channel and season offsets | −0.11% | 0.44% |
| D5 binary, channel and season offsets | +0.57% | 0.57% |

We fitted log flux with a signed cosine coefficient. Uncertainties cluster observations separated by gaps of at most 0.04 d, giving 27 groups in D6 and 31 in D5. Longer correlations can remain. In the main D6 fit, 43 residual degrees of freedom remain and the nuisance fit preserves 83% of the template power. Injecting a 5.7% modulation at the specified phase gives a fitted increment of 5.69%. Leaving out one group at a time gives −0.03% to +0.43%. Moving the assumed maximum from phase 0.90 to 1.00 gives +0.12% to +0.36%. There is no exceptional peak at this period in the [nearby-period checks](phase_checks.csv).

The 2010-scale variation did not recur in these measurements. Smaller signals, a different phase, short episodes and a change of state remain possible. The DR1-only channel fit gives −0.37% ± 0.41%. The QR3 sample alone lacks enough repeated wavelengths for that fit, so its [smooth-spectrum estimate](phase_fits.csv) is only a diagnostic.

## Image checks and reproduction

We obtained all 289 [selected detector images](selection.csv) and recorded [cutout hashes](manifest.csv). Several detectors can observe together. We fit the image, variance and flag planes using their own astrometric and wavelength solutions and the nearest [effective point spread function](https://caltech-ipac.github.io/irsa-tutorials/spherex-psf/). The model permits a shared position correction, a local background, the moving star with parallax, a source at the 2010.5 position, and two catalogue stars about 32 and 34 arcseconds away. Flagged pixels are excluded except for the catalogue-source indicator. The D6 median position correction is 0.033 pixel.

The two shorter-wave detectors lost much of the stellar core to overflow flags. No D3 or D4 exposure passed the original selection. An exploratory [fit to unflagged wings](wing_check.csv) retained 27 of 69 and 70 of 77 images respectively. The median residual at the old location is −0.030 mJy on D3 and +0.072 mJy on D4. The masked cores make these less reliable. They play no role in the main conclusion.

From this directory, with the [WISE response and Vega reference](../infrared/fetch.py) in place, run the following.

```sh
python acquire.py
python fit.py
python fit.py --neighbor
python wings.py
python spatial.py
python phase_check.py
python diagnose.py
python figure.py
```

This analysis uses public SPHEREx [DR1 spectral images](https://doi.org/10.26131/IRSA678), [QR3 spectral images](https://doi.org/10.26131/IRSA662) and the [DR1 cube wavelength grid](https://doi.org/10.26131/IRSA679), retrieved through the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/). SPHEREx is a NASA-funded collaboration between the Jet Propulsion Laboratory and the California Institute of Technology. See the [data release documentation and credits](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html).
