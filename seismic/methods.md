# Reproduction

Run `archive.py`, `screen.py`, `validate.py`, then `power.py`. The [lock](lock.json) protects the predictions. The input archive is [VizieR tables 4, 5 and 9](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/276/69) plus [Gaia TAP](https://gea.esac.esa.int/archive/). Subtract the tentative DR4 parallax bias. Use unique probable DR3 matches. No mid-infrared selection.

For each radius R in solar units, fit G + 5 log₁₀(Rϖ/100) and the analogous Ks quantity with ϖ in mas. [Local fits](screen.py) use 96 other stars at the same evolutionary stage, with decreasing weight for large residuals. Colour partly controls for reddening. The scatter floor includes formal radius, parallax and Ks errors. Use the smallest of six deficits and the largest scatter. The alternative radii use median [raw scaling estimates](https://academic.oup.com/mnras/article/527/3/8535/7458653) per group from the filtered measurements.

[Convert](energy.py) the conservative deficit d in magnitudes to a fraction 1 − 10^(−0.4d). Use the smallest radius and [photon responses](../radiance/inputs.csv), including a [3.3% W4 shift](https://arxiv.org/abs/1411.5444). Over [a,b] kelvin the Planck function divided by T⁴ is bounded below by B(a)/b⁴. Minimize over contiguous 0.1 K intervals. Any nonnegative mixture weighted by fractions of the lost power obeys the same three bounds.

## Validation and sensitivity

Use unique matches, uncontaminated point-source flags and [band quality](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html). Convert the magnitude minus three errors to an upper flux estimate. Retain U as a 95% catalogue limit. KIC 7619945 has a persistence flag in W3. The lower bounds contain **no photospheric term**.

The auxiliary Ks-scaled Planck approximation overpredicts photospheres. Median observed/model is 0.72 in grade A W3, and 0.71 for 196 grade A W4 stars with Ks < 8. This makes the excess cut stricter. KIC 6522489 (AllWISE J192721.96+415425.0) gives 1.72 and 7.02.

[Simulations](power.py) add warm light to Ks, W3 and W4 after attenuation. Hold stellar parameters, catalogue entries, flags and peers fixed. For a censored band, assume zero baseline flux and use the full limit as one noise scale. Impose a 5% noise floor on simulated infrared measurements. No image-level completeness or new seismic detection is modelled.
