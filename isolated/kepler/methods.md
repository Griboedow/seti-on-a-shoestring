# Rebuilding the simultaneous K2 test

The [plan](plan.md) gives the cuts and the dated change to the isolation control. [Findings](findings.md) describes the actual coverage. The K2 products are final long-cadence light curves, including SAP values at times normally masked by quality filters. This does not recover data omitted by the mission.

## Offline check

Use the repository's [Python dependencies](../../requirements.txt). From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python -Werror isolated/kepler/verify.py
```

This independently rebuilds the two isolation orders, peer counts, sampled K2 losses, all paired depth estimates, shifted trials and injection counts. It checks the Palomar timing against Astropy's light travel times at 97 distributed epochs and normalizes the TESS apertures from their retained fluxes. [episode.npz](episode.npz) preserves the 22 relevant K2 series, both TESS headers and both calibrated image strips. The verifier derives the K2 baselines again, checks the image hashes and repeats 132 aperture measurements by numerical integration. It uses baseline summaries for the other K2 stars and the DR24 median and scatter per object. Repeating the full target selection, ZTF baseline estimation or image photometry for other times requires archive access.

## Full reduction

Use the same environment with PyArrow 27.0.0 added. The following commands run inside this directory, write compressed reductions beside the code and put caches in `scratch/`. The snapshots limit transfers to products used here and check their hashes. Omit both `--snapshot` options only when deliberately building a new sample. The downloads total several GB, with the largest files processed one quadrant at a time in memory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python sources.py
python k2_archive.py --snapshot
python tess_archive.py --snapshot
python ground_archive.py
python k2_measure.py
python ground.py
python tess.py
python match.py
python contrast.py
python plot.py
python verify.py
```

* [sources.py](sources.py) combines the [published overlap](https://doi.org/10.6084/m9.figshare.7227260) with the [K2 science table](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:K2/url/missions/k2/catalogs/k2_ktc_epic_science_v.csv.gz) and [IRSA science image metadata](https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci). The first 80 field / CCD / quadrant combinations per campaign are in [tiles.csv](tiles.csv). A linear WCS with 30-pixel edge margins predicts visits. C19 ranking favors the planned stable interval. Searches use the whole campaign on selected chips. A projected visit can lack a source or a detection.
* [k2_archive.py](k2_archive.py) uses keys in `k2_files.csv.gz` relative to [MAST on AWS](https://stpubdata.s3.amazonaws.com/k2/public/). SHA-256 covers each downloaded FITS file. [k2_measure.py](k2_measure.py) applies the frozen noise and variability cuts to the targets. The `*_stars.csv.gz` tables give the counts before and after the cuts by flag. `*_cadences.csv` counts usable stars and triggers. Every row of `*_hits.npz` and `*_pairs.npz` includes the EPIC ID, K2 cadence, quality bit field, midpoint, SAP and reference flux. SAP zeros and negatives remain. Zero PDCSAP placeholders are excluded from the optional detrended comparison. The `*_windows.csv.gz` files include nearby cadences and moment-centroid changes against the same local reference rule.
* [tess_archive.py](tess_archive.py) reuses the [FFI reader](../../parallax/ffi.py) on [TESS camera 1 CCD 3](https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=tess/public/ffi/s0002/2018/&delimiter=/). SHA-256 covers the two headers through the start of image data followed by big-endian float32 pixels in columns 1640–2027 and rows 0–109, zero based. Use release 42 with 900 frames per file and zero DQUALITY. Late duplicated release 2 filenames differ by one second. [tess.py](tess.py) uses the per-frame WCS and exact circle–pixel intersections. Sky uses pixel centers at 4–6 pixels. `tess.npz` gives frame by target fluxes in order of increasing radius and the target-specific light-time correction in seconds. [tess_support.csv](tess_support.csv) counts K2 rows with a finite aperture flux before any quiet-star cut.
* [ground_archive.py](ground_archive.py) checks all listed [DR24](https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/) files against their published MD5 sums. See [ztf_files.csv](ztf_files.csv). `objects.csv.gz` gives all positional matches with the median clean magnitude and robust fractional scatter over the release. `detections.csv.gz` holds seasonal detections. In [ground.py](ground.py) the 3-second heliocentric tolerance identifies a frame, then its actual midpoint determines the barycentric time. `visits.csv.gz` records the first failed condition for each projected star and frame.
* [match.py](match.py) uses BJD TDB minus 2454833 for all K2 and converted midpoints. TESS starts and ends in its manifest are spacecraft TDB minus 2457000. Fit a constant K2-duration box to the TESS losses with predictor equal to each FFI's fraction inside the box. Divide the weighted sum of losses by the sum of squared fractions. The scatter of the fitted depth assumes equal independent errors. ZTF uses the mean signed loss and mean score of visits inside the box. Signed scores are screening statistics. Neither independence of neighboring measurements nor Gaussian tails are guaranteed.
* [events.csv](events.csv) records peaks in either order, once if identical, with offset counts. `offsets.csv.gz` pools tests by arm, K2 quality class and displacement. A displacement is an integer times K2 TIMEDEL from the observed peak. Only second-instrument coverage is required at the shifted times. The column `independent` in [injections.csv](injections.csv) counts triggered boxes passing the other telescope alone, before isolation and the peer veto. The ground `strong` count additionally requires two positive detections. Injection changes the normalized flux by a factor of one minus the imposed depth, scaled by the integrated overlap for each TESS exposure. Only the tested box changes in K2. Other stars, baselines, noise estimates and flags stay fixed.
* [contrast.py](contrast.py) computes the post hoc ratios for the two TESS frames over K2 cadence 168205. [contrast.csv](contrast.csv) gives corrected contrasts, timing weights and residuals in empirical scatter units. [reference_contrasts.csv](reference_contrasts.csv) retains the simultaneous medians of the same 21 stars on the earlier adjacent pairs. The offline verifier checks them directly against `tess.npz` even if an ordinary local fit is impossible.
