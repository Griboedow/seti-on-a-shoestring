# TESS checks a shared dip in K2's final campaign

**27 December 2026 · Cross-survey reanalysis.** No isolated K2 dimming gained independent support. The strongest apparent event had a median 55.5% loss across 22 quiet stars. Two simultaneous TESS images contradict that half-hour eclipse model. The motion of the stars on the K2 detector points to a spacecraft error. Other peaks mostly lack an independent observation.

![Shared loss across K2 stars, centroid motion and measured versus predicted contrasts in the simultaneous TESS images](overlap.png)

## What TESS should have seen

At BJD 2458378.969 on 17 September 2018, **21 of 22 stars triggered in the same K2 exposure**. All 12 apparently isolated peaks on the TESS list fell there. The [measurements](coarse.csv.gz) show a median 3.36-pixel centroid displacement across the 22 targets. By the next exposure the median loss fell to 4.3% and the displacement to 0.77 pixels. Eleven preceding samples, about 5.4 hours, are missing for every star. PDCSAP contains zeros at the event and supplies no independent measurement. Every target has the coarse pointing flag. The [K2 handbook, §2.3.1.3](https://archive.stsci.edu/missions/k2/doc/KSCI-19116-003.pdf) explains that this flag uses 4-second telemetry.

[Barclay and Barentsen](https://arxiv.org/abs/1810.08835) identified 171 possible K2 and TESS overlaps. [Caudill et al.](https://doi.org/10.3847/2515-5172/ad4d8b) studied flares in 39 M dwarfs. We checked dimmings at masked times using independent Sector 2 aperture photometry. The original box fit on all 22 stars gave a median TESS loss of **−0.034%**. The largest was 1.01% and no score exceeded 1.76 noise units.

We added a [post hoc contrast check](plan.md#adjacent-tess-frames-27-december-2026-1219-utc) when reference frames were temporarily unavailable. This was after extracting fluxes and before inspecting the two central values. Both tests use the same TESS images.

A loss lasting exactly one K2 cadence would occupy about 26% of [TESS frame 7271](https://stpubdata.s3.amazonaws.com/tess/public/ffi/s0002/2018/260/1-3/tess2018260102940-s0002-1-3-0121-s_ffic.fits) and 72% of [frame 7272](https://stpubdata.s3.amazonaws.com/tess/public/ffi/s0002/2018/260/1-3/tess2018260105940-s0002-1-3-0121-s_ffic.fits). The second image should be fainter. We divided the difference in flux by the sum and removed each star's usual contrast.

* Across the 21 triggers, the predicted median contrast was **+18.03%**. [TESS measured +0.003%](contrast.csv). Of [165 earlier pairs](reference_contrasts.csv) of the same stars, 88 had a lower ensemble median.
* All 21 predictions exceeded the observations by at least five empirical scatter units in all three apertures, even moving the box by two seconds in either direction. At half depth, 20 still did. All stars share the same two images. These are descriptive discrepancies without an independent-trials probability.

This tests a specific duration, alignment and depth in the measured light. A longer event extending into the preceding gap could dim both frames similarly. Different colors and additional light in TESS's larger pixels can also change the depth.

## How many dips could we check?

The [original plan](plan.md) required a loss of at least 3% and seven robust scatter units within one 29.42-minute K2 exposure. No other trigger could lie more than four cadences from the deepest. A simultaneous trigger in 5% or more of at least 20 other quiet stars vetoed it. A second telescope had to show at least five noise units and half to twice the K2 loss. One ZTF observation was provisional. TESS needed at least 80% time coverage and positive losses in two additional apertures.

| Second telescope | K2 files read / chosen | Quiet stars | Paired windows / usable K2 windows | Paired masked / usable masked |
|---|---:|---:|---:|---:|
| TESS, C19 | 171 / 171 | 22 | 2,743 / 10,119 | 151 / 550 |
| ZTF, C17 | 207 / 2,798 | 77 | 681 / 247,000 | 74 / 16,908 |
| ZTF, C19 | 28 / 2,916 | 1 | 5 / 462 | 0 / 22 |

Intermittent HTTP 503 errors limited the search to **388 of 5,867 distinct K2 targets**. The ground sample includes four matching [previously cached products](../../transitfront/lagrange/files.csv). Neither availability nor transfer order establishes random sampling. We obtained 202 usable TESS images. [All 171 positions](tess_support.csv) have temporal coverage, 122 passed stellar cuts and 22 passed K2 stability cuts. Of 5,892 masked K2 rows for these 22 stars, only 3,076 had measured aperture flux and 550 had a valid local baseline. The C19 files contain only 740 of the 1,291 nominal campaign rows. Missing values cannot count as dimmings.

For ZTF we ranked quadrants by projected coverage. All 320 selected [DR24 files](ztf_files.csv) passed the archive MD5 check. Of 120,795 projected visits, 7,150 failed frame quality, 9,128 lacked a matching catalog object and 114 lacked a detection at the predicted epoch. Another 1,945 failed catalog flags, six failed measurement cuts and 95 had too few reference visits. The remaining 102,357 measurements cover 5,215 targets before K2 cuts. Their heliocentric times agree with frame midpoints within 0.44 seconds.

After deduplication, 3,427 paired star-cadence windows cover 89 of 99 quiet stars at 161 K2 cadences. They include 225 masked windows. Of 2,979 distinct K2 triggers including repeats, 21 have usable simultaneous measurements. All 21 belong to the same pointing excursion above.

## A limitation of requiring isolation

In C17, 72 of 77 quiet stars triggered at cadence 159403. All 72 carry the thruster and coarse pointing flags. That alone can disqualify an otherwise isolated eclipse anywhere else in the campaign. [Kruse et al.](https://arxiv.org/abs/1907.10806) removed cadences with clustered transit times before planet searches in earlier K2 campaigns. After seeing this effect in K2, we [recorded a secondary test](plan.md#supplement-on-27-december-2026-1200-utc) before matching individual second-telescope losses. It removes common triggers before choosing the peak and testing isolation.

The primary rule kept zero peaks. The secondary test kept nine, all unflagged. Five occurred at C19 cadence 168457, where eight of only 17 measured stars triggered. The veto lacked its minimum of 20 peers. None of the nine had simultaneous coverage. Moving the boxes by ±5 through ±180 K2 cadences gave only three sampled offsets for these peaks and 85 for the vetoed peaks, with zero passes. This offers little calibration.

| Masked injections | Paired | Primary recovery at 3%, 10%, 30% | Secondary recovery at 3%, 10%, 30% |
|---|---:|---:|---:|
| TESS, C19 | 151 | 4, 8, 8 | 5, 81, 86 |
| ZTF, C17 | 74 | 0, 4, 4 | 0, 46, 58 |

At 30%, the secondary rule recovered 86/151 observed TESS windows but only 86/550 eligible masked windows. For C17, only three of 58 provisional recoveries also had two positive ZTF exposures. Over the eligible masked sample this is 3/16,908. Zero-depth injections gave no recoveries. Neither primary sample supports an 80% sensitivity claim.

We injected one full-cadence loss at a time into recorded fluxes. Shorter events, dilution, saturation or loss of detections before catalog creation can further reduce recovery. There is no useful occurrence-rate bound here.

[Methods and inputs](methods.md) · [Event table](events.csv) · [Injection counts](injections.csv) · [Offline verifier](verify.py)
