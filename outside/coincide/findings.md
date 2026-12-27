# LHS 1817 came within about 90 seconds of simultaneous optical and infrared coverage

**No exposure overlap was established.** On 24 September 2015, the midpoint of a MEarth telescope 6 exposure came 101.9 seconds after the midpoint of NEOWISE scan 63980a, frame 65. Subtracting half the 16.038 s optical and [7.7 s infrared](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec1_3.html) durations leaves a gap of about **90 seconds**. The second closest infrared scan, 63976a, was 397.3 seconds from its nearest optical midpoint.

The [planned comparison](https://github.com/Griboedow/seti-on-a-shoestring/blob/2a8ac41/outside/coincide/plan.md) used the 289 [accepted NEOWISE scans](../../floor/target.csv) from 2014 onward. Each entry below gives **distinct infrared scans** and, in parentheses, the number of optical–infrared pairs within the stated midpoint separation.

| Optical series | Within 15 min | Within 1 h | Within 1 day |
|---|---:|---:|---:|
| [MEarth DR11](mearth.csv.gz), 2014–16 | 2 (20) | 3 (60) | 11 (836) |
| [ASAS-SN V](../ground/lhs_v.csv), 252 epochs | 0 | 3 (3) | 71 (81) |
| [TESS](../../tides/sectors.csv), five sector spans | 0 | 0 | 0 |

Both MEarth telescopes sampled the same two infrared scans within 15 minutes on one night. The counts agree for all 7,377 timestamps and the 6,507 passing the [earlier cuts](../../redlight/modulation.py). [All 63 pairs within an hour](pairs.csv) resolve to individual [W2 frames](../../phase/neowise.csv). In that table positive offsets mean optical observations came later. These pairs do not measure simultaneous colour or exclude a short event inside a gap. The stronger [2010 signal](../../redlight/findings.md) lies outside this test.

## Did the brightness change in the same direction?

**Yes, but the infrared difference was smaller than its uncertainty.** The two W2 scans were 3.148 hours apart. The [follow-up plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/8cacf26/outside/coincide/flux_plan.md) used the same 15-minute windows and was fixed after seeing the W2 values and before examining the matched optical brightness. We took the median differential magnitude in each window and converted the difference to a flux ratio.

| Measurement | Samples near 63976a / 63980a | Flux change | Nearest sample only |
|---|---:|---:|---:|
| NEOWISE W2, 4.6 µm | 1 / 1 | −1.37% | −1.37% |
| MEarth 2, red optical | 4 / 8 | −0.48% | −0.46% |
| MEarth 6, red optical | 4 / 4 | −1.00% | −1.12% |

W2 fell from 124.33 to 122.63 mJy. The difference was **−1.71 ± 1.93 mJy**, using independent formal errors from the [scan weights](../../floor/measure.py). Of [218 other W2 pairs](lags.csv) separated by the same interval within 15 minutes, **114** changed by at least as much in either direction. The selected UTC date was excluded. Pairs share scans. The change cleared neither the twice-error requirement nor the 95th percentile of absolute changes (6.52 mJy).

[All 20 optical measurements](optical.csv) retained the same segment, instrument version and meridian side within each telescope. Airmass fell from about 1.52 to 1.17 and image widths grew. Two later telescope 6 frames have zero-point corrections below −0.5 mag, a [survey caution](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt). We kept both as planned. The survey-corrected medians also [give declines](changes.csv), but their correction assumes constant brightness. One night, shared atmospheric conditions and the system's ordinary orbital variation leave the sign agreement inconclusive.

**Follow-up** · [Direct images](../../resolve/visit/findings.md) show that the earlier of the two W2 measurements has a missing central pixel. The direction of the infrared change depends on the aperture. The [optical changes](../../resolve/night/findings.md) agree with a forecast using other nights.

## Timing and checks

We converted UTC scan means to BJD TDB with Earth's projected barycentric position. [MEarth](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt) supplies BJD TDB midpoints accurate to a few seconds. NEOWISE clock uncertainty and the omitted satellite position are small relative to 90 seconds. [ASAS-SN](https://asas-sn.osu.edu/photometry/dd3471e0-4c1b-5a21-88ef-b6d27997f551) reports field-center HJD. We assumed UTC and added the Sun's projected barycentric delay. The nearest epoch was 21.3 minutes away, beyond the archive's roughly 200 s timing caution. Individual shutter intervals are unavailable here. Even treating the five [previously studied TESS sectors](../../tides/findings.md) as continuous, the minimum gap is 37.46 days.

Run [`python match.py`](match.py) and [`python verify.py`](verify.py) offline with NumPy, pandas and Astropy. The checks repeat the [counts](summary.csv) by sorted ranges and compare scan means with individual frame times. Optional [`python fetch.py`](fetch.py) uses requests to rebuild the timing table from [two checksummed MEarth files](../../redlight/manifest.csv).

Run [`python flux.py`](flux.py) and [`python check_flux.py`](check_flux.py) for the offline brightness comparison. The check enumerates the W2 pairs independently and recomputes the optical ratios in log flux. Add `--extract` to `flux.py` to rebuild the matched photometry from the same raw archives.

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
