# A repeatable upper level in flare stars

What if an optical source hides among flares but repeatedly stops at one power level? A regulated emitter could produce flat peaks of different lengths at the same fractional brightness. [Flat-topped flares](https://doi.org/10.3847/1538-4357/ac426e) occur naturally. [Morphology studies](https://arxiv.org/abs/2412.12989) normalize each peak. We found no test predicting a star's recurring flat level in later sectors using its earlier upper envelope.

- Use the [flare catalogue](../footprints/events.py) through TESS sector 69. Require ≥6 events over ≥2 sectors. Take the median of the three highest peaks, with widths spanning a factor ≥1.5. Require a level of 1–50% and T = 9–15 in later observations. Exclude our [flare crossing sample](../footprints/predictions.csv).
- Rank by fractional range of the top three. Keep up to 512 stars, three later sectors per star. Use the first 12 for the primary test, the rest to calibrate coincidences. Freeze levels before opening those light curves.
- Require peaks on different days, flat for ≥8 minutes at the predicted level in two reductions, with quiet shoulders. Reject higher sustained peaks. Compare shifted levels and inject plateaux before searching.

A power limit applies only to the extra light. Intrinsic variability, blending and [detector processing](https://heasarc.gsfc.nasa.gov/docs/tess/TESS-CosmicRayPrimer.html) can imitate or erase one.
