# A return to the same patch

[Convert](timecheck.py) catalogue barycentric times to spacecraft time. Against 111,317 earlier TESS corrections the largest error was 0.0033 s. Project the [JPL trajectory](vectors.csv) perpendicular to each star. [Find](predict.py) every interior minimum of distance to the first point. Halving the bracketing interval from one hour to 30 minutes gave the same predictions.

Use two-minute [SPOC photometry](https://archive.stsci.edu/missions-and-data/tess/data-products.html), quality zero. Within three widths fit a quadratic plus the predicted Gaussian integrated over each exposure. Require two samples within half a width and three on either side at 1.25–3 widths. Divide the fitted peak by the local baseline. Correct raw aperture dilution with CROWDSAP.

Require both corrected and raw estimates within a factor two of prediction. Rank the smaller estimate against ≥2,140 other cadence shifts outside six widths in the same sector. Require (1 + ties or stronger)/(1 + valid) × 107 ≤0.05. The two reductions share pixels. Compare with simple annual repeats and inject at the fixed times after photometric processing.
