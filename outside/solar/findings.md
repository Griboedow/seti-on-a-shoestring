# A solar telescope had HD 139139 in view during three K2 dips

**SOHO recorded 38 short exposures inside three nominal dip windows.** Its LASCO C3 coronagraph was looking at the Sun as HD 139139 passed through the field in November 2017. The source appears in the stacked images. Scattered light and detector noise swamp a dip at the K2 scale. This independent camera can neither confirm the dips nor rule out an artifact in K2.

![Two stacks outside the K2 dips with a 2.5-pixel aperture, contrast scatter compared with the estimated K2 loss, and all 147 usable measurements against the dip windows](soho.png)

## How much of each dip was observed?

The [plan](plan.md) selected the three [K2 events](../../smear/events.csv) with useful solar elongations. We found 149 full-size clear-filter, clear-polarizer images in the [NRL level 0.5 archive](https://lasco-www.nrl.navy.mil/lz/level_05/). Two outside the windows failed checks. Frame 32521845 failed registration and 32521841 had missing pixels near the star.

| K2 event | Date in 2017 | Separation from Sun | K2 depth | Nominal duration | C3 frames inside | Total exposure |
|---|---|---:|---:|---:|---:|---:|
| 25 | Nov 14 | 4.9° | 196 ppm | 1.17 h | 3 | 52.8 s |
| 26 | Nov 16 | 2.8° | 237 ppm | 6.42 h | 29 | 515.6 s |
| 27 | Nov 16 | 2.6° | 228 ppm | 1.07 h | 6 | 105.6 s |

The [timeline](timeline.csv) gives two estimates of barycentric time in days since BJD 2454833. The planned estimate uses [header midpoints](https://lasco-www.nrl.navy.mil/index.php?p=content/keywords) and Earth's position. We then used [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) vectors for SOHO (−21) and subtracted 25.0–65.9 s from the camera clock using the preceding [calibration record](https://soho.nascom.nasa.gov/solarsoft/soho/lasco/idl/data/calib/TIME_DIFF.DAT). We followed NRL's [clock lookup](https://soho.nascom.nasa.gov/solarsoft/packages/nrl/idl/nrlgen/lascoeit/time_correction2.pro) and [sign convention](https://soho.nascom.nasa.gov/solarsoft/packages/nrl/idl/nrlgen/lascoeit/adjust_all_date_obs.pro). The figure uses corrected times.

Both methods and the neighboring clock records give the same nominal counts. No corrected exposure crosses a nominal edge. One midpoint lies 56.5 s inside event 27. Removing frames within two minutes of any edge leaves 3, 29 and 5 in the dips. With header timing this also removes one baseline frame near event 25. Neither cut changes the conclusion. Calibration gaps reach 8.08 h and [the K2 centers and durations](https://arxiv.org/abs/1906.11268) themselves have uncertainties of minutes. Individual memberships near an edge remain uncertain.

## Is the source measurable?

We located the field with bright [Gaia DR3 stars](stars.csv.gz), excluding the target and its surroundings. We fitted an affine map and then quadratic and radial terms on each frame. The median distance to the nearest peak for 20 reserved stars was typically 0.176 pixels and below 0.25 pixels on each retained frame. The pair moved from x ≈ 851 to 662 near y ≈ 521 in zero-based detector coordinates. See the [astrometric checks](astrometry.csv).

We subtracted the detector offset, divided by exposure time, removed each pixel's temporal median separately in the two observing blocks, and interpolated onto a grid centered on the moving star. We subtracted the median between 4 and 7 pixels and summed inside 2.5 pixels. The two [median stacks](stacks.csv) use 44 and 65 exposures outside the windows. The white circles mark the aperture. A bright [comparison star](controls.csv) at G = 4.05 gives 556 and 566 counts/s. The scale of about 56 arcsec per pixel leaves both members of HD 139139 unresolved. A G = 10.70 neighbor lies about three pixels away and a G = 9.28 star lies in the sky annulus.

For each of 278 nearby [tracks](tracks.csv) displaced by 12–60 pixels we repeated the extraction, keeping only complete tracks per block. We subtract the median of their out-of-event levels to estimate the source. It reaches just **2.72 and 0.91** times their robust scatter (1.4826 times median absolute deviation), below the required three. At 1.5 pixels the first block reaches 5.59, but the count rate increases during event 25. No aperture gives a convincing dip.

| Event | Nearby tracks | Measured loss | Scatter of control losses | Illustrative loss at K2 depth |
|---|---:|---:|---:|---:|
| 25 | 278 | −0.211 | 2.128 | 0.000483 |
| 26 | 264 | −7.824 | 2.754 | 0.000503 |
| 27 | 264 | −2.297 | 3.908 | 0.000484 |

All entries for loss are detector counts per second. Positive means the outside median exceeds the inside median. The final column assumes the uncertain source estimates of 2.47 and 2.12 counts/s and the same fractional depth as K2. The different passband, blends, shifting corona, read noise and possible attenuation during subtraction preclude a calibrated fractional limit. The apparent rise in event 26 illustrates how large these residuals can be.

## Would the measurement recover a real dip?

We [injected](injections.csv) fixed losses into the extracted comparison tracks and checked whether each loss ranked in the top 1% against the remaining tracks. At the K2 depth, **2/278, 2/264 and 2/264** passed, identical to zero, tenfold and hundredfold depth. Even removing the entire estimated source yielded 20, 6 and 2 passes. The offsets share sky and detector pixels. This measures the sensitivity of the contrast rule alone. It leaves out the source requirement and any losses before aperture extraction. Recovery falls far short of the planned 80% needed for a meaningful exclusion.

## Reproduce

Run these commands here with the [project dependencies](../../requirements.txt).

```sh
python timecheck.py
python score.py
python verify.py
python plot.py
```

[Timing](timecheck.py) uses the [stored vectors and clock samples](soho.csv). [Scoring](score.py) uses the [apertures](apertures.csv.gz) at three radii. [Verification](verify.py) recounts the intersections and adds the losses explicitly to individual measurements for all 27 [contrasts](contrasts.csv) and 135 recovery tests. To rebuild from the [149 original files](frames.csv), run `python retrieve.py`, `python register.py`, `python light.py` and `python timecheck.py --refresh --headers` before rerunning the offline steps. Archive retrieval requires about 300 MB of images.

SOHO is a joint ESA and NASA project. LASCO data courtesy of the SOHO/LASCO consortium. We used ESA Gaia data processed by [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium).

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
