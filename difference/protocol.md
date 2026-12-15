# Predict a changing heat source at 22 µm

A surface could change its visible area at fixed temperature. Constant starlight and background cancel from differences. Dust or a changing view of a binary can do this too. [WISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_2a.html) already tabulates interband correlations. Our [binary test](../magnetic/protocol.md) used known orbits. We found no nearby-star survey predicting **each W4 scan from two shorter bands with no period or mean-excess cut**.

1. Use the [14,482 optical comparison dwarfs](../shortwave/hosts/select_stars.py) beyond 20 pc, before the [infrared quality cuts](../shortwave/hosts/findings.md). Exclude prior magnetic targets. Select their first 2010 four-band visit with ≥10 clean W2 and W3 scan pairs. Do not fetch W4 values yet.
2. Fit arbitrary area per scan plus constant light in each band. Compare a 250–1,200 K grey spectrum with a hot star and each band varying alone. Rank by the weakest improvement in χ² over those alternatives. Freeze up to 12 forecasts and 512 random controls before requesting W4.
3. Score the predicted W4 changes with a floating baseline only. Require ≥8 matched scans, improvement ≥16 against both constant and hot predictions, and permutation p × 12 ≤0.05. Check neighbours, influential frames and detector position for any survivor. Measure recovery on real scans.

The surveys share pointing and calibration. Agreement would warrant independent observations.
