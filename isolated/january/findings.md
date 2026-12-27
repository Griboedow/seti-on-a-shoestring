# The January dip was an eclipse already in a catalog

**Gaia and TESS both saw TIC 256299188 dim on 2 January 2020.** The short test failed. The longer comparison recovered a broad minimum. [Montes, EMONT GOLD v1.1](https://doi.org/10.5281/zenodo.24886983) already lists this star as **EMONT V54499** with a 40.9658047-day period. We credit that identification and stop the discovery claim.

## Why this date was separate

After inspecting the dates of the [catalog-selected sample](../gaia/findings.md) we noticed a final interval of overlapping observations. Of seven [sector 20 positions](coverage.csv), two fell off the detector and four on silicon failed the original selection. We [fixed one image prediction](plan.md) for Gaia DR4 2258964167029150208 at spacecraft JD 2458851.224714 TDB. This exploratory extension leaves the original sector 1–19 result unchanged.

* Gaia lost 17.87% in G, 18.26% in BP and 17.68% in RP. Eight AF samples were usable. The weakest loss after margins in the best seven was 16.78% with quoted errors and 16.68% with [additional error](../sky/corrected.csv). One of 77 comparison stars lost 13.8% some 14.7 seconds later. The veto required two.
* The predicted instant was 417 seconds from the nearest nominal exposure boundary. The short comparison gave −1.36 and −1.63 against the dimmer flank. Neither one-day control passed. A simulated extra loss throughout the exposure passed, while a 300-second injection fell short.
* The [exploratory longer comparison](../sky/findings.md) found 104.79 e⁻/s missing against 94.72 expected. The loss is centered within 0.053 pixel of the coordinate. None of 11 usable shifted images passed. The [nearest tested neighbor](../sky/blends.csv) brightened slightly in the same Gaia scan.

EMONT reports a 0.147 mag primary in the r band. A zero value for secondary depth and a phase of 0.5 in that row do not supply a measured secondary timing. The [independent ground fit](../ground/findings.md) made a separate prediction for that timing. See the [later TESS test](../secondary/findings.md) and the [first-mission test that missed its rank threshold](../repeat/findings.md).

[Position](ranked.csv) · [Field comparison](field.csv) · [Detector test](detector.csv) · [TESS frames](frames.npz) · [Image scores](scores.csv) · [Sensitivity](duration.csv) · [Reproduction](../sky/methods.md) · [Overview](../README.md)
