# Checks on arrival times and the receiver

This analysis reuses the [three sectors](../word_clock/later.csv) that motivated the timing correction. It tests a distinct prediction on familiar light curves. The held phase is estimated in sector 53 and carried forward without a later search to improve it. Later maxima are diagnostic.

| Sector | Retained 12 h chunks | Words per tested phase | Aperture peak | Rank at the sector 53 origin |
|---|---:|---:|---:|---:|
| 53 | 42 | 967–1,024 | 80 s | 0.936, including phase selection |
| 54 | 50 | 1,336–1,369 | 275 s | 0.525 |
| 55 | 52 | 1,234–1,285 | 105 s | 0.196 |

The offset between barycentric time and the nominal sample count starts at zero at cadence 6551460. Within the analyzed chunks it ranges from −5.63 to +42.15 s. It changes by at most 0.02 s across any complete 37-sample window. We interpolate the differences of two one-minute sums with a single fractional delay across the word. The 5 s phase spacing oversamples the 20 s cadence. Timing errors below one sample describe estimates over many repeated simulated words. No individual observed exposure gains time resolution.

We compare clocks on the same later chunks, with each clock using its own sector 53 choice. The barycentric score minus the camera score was +0.00423 in sector 54 and −0.00583 in 55 for aperture flux. The combined upper rank was 0.589, and 0.563 for corrected flux. None of the simultaneous background, centroid, formal error or coverage controls passed twice. No three-sector detection triggered the comparison-star follow-up.

## Conditional sensitivity

| Injected clock at 2% depth | Detected | Favored barycentric time |
|---|---:|---:|
| 720 s, starts on a 20 s grid | 36/36 | 36/36 |
| 720 s, continuous starts | 36/36 | 24/36 |
| Period shorter by 2 ppm | 36/36 | 9/36 |
| Period longer by 2 ppm | 36/36 | 10/36 |
| Period shorter or longer by 10 ppm | 0/36 each | 0/36 each |
| Camera cadence, continuous starts | 36/36 | 0/36 |

At 1% dimming, 17 of 30 detected arrivals mapped to the nearest grid point. Median absolute error over the detections was 2.40 s, with a 90th percentile of 4.77 s. The phase errors in the [full table](replays.csv) compare the estimated barycentric position to the simulated origin at the common epoch. For a camera or drifting input there is no single correct barycentric position across all visits. Independent half choices and white noise gave no detections. Signals imposed on the camera clock at 8% behaved like the 2% camera test. All replays share the measured masks. Dimming already measured samples approximates exposure integration and cannot recalibrate the detector or its selection effects.

## Reproduce

Run from this directory. NumPy and pandas suffice for offline replay. The [design](plan.json), [calibration](calibration_lock.json) and [result](results_lock.json) digests check consistency. They do not provide an external timestamp.

- `python verify.py` checks the measured scans, directly evaluates fractional pair products, repeats the phase rolls independently, compares the 36 earlier injected measurements and checks one replay of each family plus the complete summary.
- `python verify.py --all` repeats all 540 simulations. Add `--raw` to check the original cached FITS files with Astropy, or `--fetch` with requests to cache any missing files locally first.
- `python plot.py` with Matplotlib renders the figure. The measured arrays, masks and 0.01 s timing offsets remain in the credited source directories. The local control_profiles.npz contains the per-chunk measurements used in the instrumental checks.

