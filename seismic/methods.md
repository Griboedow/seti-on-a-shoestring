# Reproduction

Run `archive.py`, `screen.py`, `validate.py`, then `power.py`. The [lock](lock.json) protects the predictions. The input archive is [VizieR tables 4, 5 and 9](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/276/69) plus [Gaia TAP](https://gea.esac.esa.int/archive/). Subtract the tentative DR4 parallax bias. Use unique probable DR3 matches. No mid-infrared selection.

For each radius R in solar units, fit G + 5 log₁₀(Rϖ/100) and the analogous Ks quantity with ϖ in mas. [Local fits](screen.py) use 96 other stars at the same evolutionary stage, with decreasing weight for large residuals. Colour partly controls for reddening. The scatter floor includes formal radius, parallax and Ks errors. Use the smallest of six deficits and the largest scatter. The alternative radii use median [raw scaling estimates](https://academic.oup.com/mnras/article/527/3/8535/7458653) per group from the filtered measurements.

[Convert](energy.py) the conservative deficit d in magnitudes to a fraction 1 − 10^(−0.4d). Use the smallest radius and [photon responses](../radiance/inputs.csv), including a [3.3% W4 shift](https://arxiv.org/abs/1411.5444). Over [a,b] kelvin the Planck function divided by T⁴ is bounded below by B(a)/b⁴. Minimize over contiguous 0.1 K intervals. Any nonnegative mixture weighted by fractions of the lost power obeys the same three bounds.
