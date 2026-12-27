# How much could the location of star B change the answer?

**The observed distribution of light is hard to reconcile with all 28 HD 139139 dips occurring on B.** The result held for every one of 43 field-based position corrections. We also used eight real stellar images as examples of how a dimming star would change the pixels. Six tests had enough sensitivity. All six disagreed with a common B origin, including when we reduced the injected signal by another 10%.

![Offsets relative to the original B position from 43 other stars, and observed shape scores against simulated losses using eight nearby star images](position.png)

This checks a weakness of the [shape analysis](../host/findings.md). Moving B by a deliberately large 0.30 pixel in certain directions had erased our ability to detect it. The field stars let us estimate how much the coordinates actually move when we fit the camera response. All checks use the same K2 campaign and the same selected events.

## Calibrating the location

[Gaia DR3 and DR4](binary.csv) place B about 0.626 pixel to the left of A and 0.548 pixel above it in the K2 frame. We propagated both positions to 2017.8. The two solutions agree within 0.00004 pixel per coordinate. This agreement does not measure the uncertainty in how K2 records the starlight.

Following the [position plan](plan.md), we started with [63 stars on the same CCD output](stars.csv), within 400 detector pixels of the pair. Sixteen failed catalog checks, three failed the flux cuts and one had a poor fit. We used the campaign pointing and each stamp's sky coordinates, then fitted the camera response on 64 exposures per remaining star. We used the same target response across the field so that local variations contribute to the spread. The G < 18 catalog may miss neighbors within four magnitudes for the faintest stars.

* The median correction on [43 accepted stars](offsets.csv) was −0.020 pixel in column and −0.028 in row. The [median position of B](comparison.csv) became (6.539, 6.710) in zero-based stamp coordinates, **+0.006 and +0.104** from the earlier estimate. Seventeen calibrators were within 250 pixels.
* Leaving each star out, the median error of predicting its offset from the others was 0.019 pixel. The largest was 0.042. These are sample residuals on unsaturated stars. They exclude neither a bias common to the entire field nor an effect confined to the bright blend.
* We held the spatial weights fixed and simulated a loss on B at the 43 revised positions. Their expected scores ranged from **+0.974 to +1.135**, against **+0.098 measured**. The lowest 1st percentile of the simulated scores was +0.591. For all three [alternative response templates](summary.csv) the smallest such value was +0.469. The data therefore fall below the simulated range under all four calibrations.

## Replacing the modeled loss with light from real stars

For this [follow-up](donor_plan.md), eight stars were within 0.25 pixel of B's fractional pixel coordinates after an integer translation. We used the median image from the 15 closest pointing positions on each donor. We applied no fractional shift. The 95th percentile of the distance to the fifteenth neighbor was at most 0.055 pixel. The donor centers themselves differ from B by 0.143–0.249 pixel.

We fitted the same moving contrast on the pixels shared by each pair of stamps, again excluding column 550. This retained 36–77 other pixels, which changes the measured score from the full-footprint value. We then subtracted light in the proportions measured on the donor star. The [eight comparisons](donors.csv) used the same 509 shifts as the motion check.

| Source of missing light | Tests reaching 80% sensitivity | Mismatches among sensitive tests |
|---|---:|---:|
| Original model on the smaller footprints | 8/8 | 8/8 |
| Real images | 6/8 | 6/6 |
| Real images with 10% smaller losses | 6/8 | 6/6 |

For EPIC 249711396 and 249712506 we recovered only 52% and 77% of the full donor signals. The other six gave at least 96% recovery. All measured scores were below zero. This comparison checks the **small change** due to missing photons. No pixel went negative under even the deepest simulated dip. Five donor profiles would leave some negative pixels if assigned B's entire estimated 5.34% of the baseline light. The largest 99th-percentile negative remainder was 0.177% of A. EPIC 249696009 and 249706130 passed both the sensitivity and full-image nonnegativity checks.

These conditional tests depend on an additive response outside the hidden column. The donor stamps have different coverage, color and local optics. The exercise cannot establish which individual dips are real, separate A from a local fault or reproduce nonlinear charge transport.

## Reproduce

Run the [shape study](../host/findings.md#reproduce) first. Here run `python measure.py`, `python transfer.py`, `python donors.py`, `python verify.py` and `python plot.py` in order. The [measurement code](measure.py) uses the [MAST K2 archive](https://stpubdata.s3.amazonaws.com/) and [ESA Gaia archive](https://gea.esac.esa.int/archive/). The [exposure fits](matches.csv.gz), [transfer](transfer.py) and [donor calculation](donors.py) use the project environment. [Verification](verify.py) reconstructs the geometry, all 11,264 fits, reference offsets, the four median placements and all 24 donor trials from the cached data. Credit to NASA, MAST and ESA/Gaia [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium).

[Both targets](../README.md) · [Absolute light](../light/findings.md) · [All results](../../RESULTS.md)
