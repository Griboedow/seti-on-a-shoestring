# Predict the fading at 3.4 µm

The [W2 decline](../floor/findings.md) predicts a W1 decline **if the same spectrum dimmed in proportion**. Multiplying the two W2 losses by [6.101 or 3.47 divided by 7.312](../radiance/findings.md) gives grey and selective-grain predictions. We already know uncalibrated target photometry. [Earlier work](../wings/findings.md) tested orbital variation. We found no locally calibrated test of the change in mean colour.

Reuse the 256 [local standards](../floor/controls.csv). Before opening their W1 visits, fix the primary sample at AllWISE W1 = 7.98 ± 0.10 mag. Allow up to 7% saturated pixels and apply W2 visit cuts to W1 independently. Compare half-widths 0.05 and 0.20 mag. Require ≥10 references per visit. Predict the two 2010-to-later changes and compare paired W1 and W2 residuals in held-out stars.

[Detector saturation](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1civa.html) can bias the answer. Measure how well the alternatives separate on controls. These predictions condition on the central W2 and W3 cosines, with no change in other sources.
