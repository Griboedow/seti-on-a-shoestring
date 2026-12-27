# Which image could confirm a lost measurement?

27 December 2026, 12:06 UTC. **Independent image prediction.** Reanalysis of the five [frozen positions and times](ranked.csv), SHA-256 `d2aa7e44bb8a079244b3f3521ab0ebfacf62260195ac737229f3b402adba0878`. No TESS validation flux has been read. See the [blind region plan](plan.md), [targeted plan](../gaia/plan.md) and [time conversion](../gaia/coverage.py). The same image rule will be used in the separate targeted sample after freezing its list.

## Prior evidence

We checked the [earlier dip searches](../gaia/plan.md), our previous results and Skydex paths at revision [7348e4b](https://github.com/macrogrants/skydex/tree/7348e4bc2c620949f99f571c6ccecbaf8e8b8701) for the five numeric Gaia IDs. Gaia DR4 marks all five NON_VARIABLE and provides no variability class. [Neighboring Gaia sources](nearby.csv) within the scanned regions include stars closer than one 21″ TESS pixel at four positions. Two of those neighbors have a SOLARLIKE tag. An independent match would require a further search for names, coordinates, prior eclipses and periods before any interpretation. At lock time external cross-identifications via SIMBAD and VSX returned service errors, so these checks remain open. No priority claim.

| Gaia DR4 | J2000 position from proper motion | Sector | G loss | Question |
|---|---|---:|---:|---|
| 5480795641735600896 | 07 04 35.96 −58 10 31.6 | 10 | 10.2% | Did the zero BP outlier count hide a real event? |
| 5481831003731432704 | 06 22 36.04 −60 23 41.8 | 2 | 23.4% | Do all nine clipped measurements predict a dip? |
| 2251955536316460160 | 19 13 05.96 +61 35 54.8 | 19 | 23.2% | Same test, northern field |
| 5480059965377428096 | 06 37 04.12 −60 48 26.0 | 7 | 21.5% | Same test on the faintest target |
| 1646031170922504832 | 15 25 32.42 +68 46 08.1 | 16 | 28.8% | Comparison with pre-filtered G and no AF outlier bits |

## Image test

* Use [full-frame exposures](../../parallax/ffi.md) with a 21 × 21 pixel cutout at the propagated position. Take the frame containing the Gaia time with six before and after. Use the same rule one day earlier and later. Log gaps, masks and missing data separately. Require DQUALITY zero, usable central pixels and ≥4 usable neighbors on each side within 3.5 hours of the center.
* Difference each image against the median of the two flanks. Align on integer detector pixels and fit sky, gradients, multiplicative scale and reference-image derivatives outside 3 pixels as in our [earlier test](../../parallax/subtract.py). At a fixed two-pixel radius require a loss ≥5 noise units against **both** side medians. Use the larger of propagated uncertainty and robust flank scatter, inflated for finite baselines. Repeat the test fitting only a sky plane. Long events that fill the local baseline can fail.
* Require both reductions to pass, two usable controls with no such match and a negative residual centered within one pixel of the coordinate. Check signed residuals in eight equal-radius apertures seven pixels away. Reject a shared loss if two or more also pass the five-unit test. Neighboring stars, calibrations and close companions can still compromise a position.
* Use the [TIC color conversion](https://arxiv.org/abs/1905.10694) and [TESS count-rate scale](https://heasarc.gsfc.nasa.gov/docs/tess/faq.html) to inject an achromatic G-depth loss with a Gaussian profile of width 0.9 pixel. Scale the amplitude to durations 40, 300 and 1,800 seconds divided by 1,800. Record added recoveries above the two-reduction threshold in real images, including controls. This optimistic dilution model neglects clipping and assumes the event lies inside the exposure. Timing and photospheric color are uncertain. A low-power null cannot refute the Gaia event.

## Archive format update

12:17 UTC. The public S3 endpoint returned repeated 503s after we reached a FITS header. No validation pixels were read. Use [MAST TESScut](https://mast.stsci.edu/tesscut/) for the same calibrated FFI exposures to reduce hundreds of range requests to one transfer per star. Use TIME minus TIMECORR, ±900 seconds for the nominal exposure, the cutout WCS and the original quality and uncertainty planes. Take adjacent exposures by time, keeping masks and missing edges. Flag any center within 3 s of a nominal boundary. Cross-check raw FFI timing, pixel coordinates and quality where the original server permits. The two products share observations and cannot count as two confirmations. Keep all thresholds and predictions above.
