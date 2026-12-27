# A later dimming on the 63.35-day prediction

**TIC 375033106 · independent TESS sectors · 27 December 2026** · [Plan](plan.md) · [Measurements](predictions.csv)

**Sector 98 passes the full low-background test.** On 31 December 2025 the light inside a two-pixel radius dropped by 6.00 electrons per second during the predicted four hours. Its loss centroid was 0.22 pixel from TIC 375033106 and 0.82 pixel from its nearest bright neighbor. Two other sectors also dimmed at the predicted times, but their sky levels exceeded the fixed limits.

![Three dimmings in the predicted windows. Sector 98 has the required low and stable sky. The missing light consistently lies nearer TIC 375033106 than its neighbor.](late.png)

Each left-hand curve shows flux relative to the average of both reference intervals, using a local sky plane. The middle panels show the raw background in the annulus, with the sector limit dashed in red. The right-hand panels show the missing light on the detector, using a common color scale and a different camera orientation at each visit. The cross and circle mark catalog positions.

## Why these dates?

The [original blind fit](../repeat/locked.csv) missed the [Gaia event](../sky/ranked.csv). A [separate constrained search](../south/prediction.md) found a repeating 63.35392571956558-day interval and predicted two [later losses](../south/events.csv). The sky changed strongly in one of those windows. The remaining question was whether this prediction would work with little sky contamination. The [alias and catalog review](../repeat/plan.md) covers Gaia DR3/DR4 5480059965377428096, 2MASS J06370411−6048259 and the TESS eclipsing binary catalog. Catalog absence cannot establish novelty.

We froze the new test before reading any of these images. We used the earlier [positive prediction](../south/locked.csv) unchanged, with epoch BJD TDB 2458507.059724 and half-width two hours. We did not refit the period, duration or center. Of four predictions overlapping the [MIT observing intervals](schedule.csv) in sectors 87–98, [one in sector 91](geometry.csv) was off the detector. We requested all three on-chip cases.

The [MAST TESScut](https://mast.stsci.edu/tesscut/) archives contained 59,329 exposures of 200 seconds. There were 477 flagged frames and no additional exclusions for missing times or pixels. Every predicted interval had all 72 central measurements plus 144 on each side, 4–12 hours from the prediction.

## Three independent dates

| Sector | Cycle | BJD TDB − 2457000 | Mean loss¹ | Expected¹ | Weakest score | Controls at least as strong |
|---:|---:|---:|---:|---:|---:|---:|
| 89 | 35 | 3724.447124 | 7.30 | 7.79 | 14.00 | 0 / 102 |
| 97 | 39 | 3977.862827 | 7.88 | 7.93 | 8.14 | 0 / 199 |
| **98** | **40** | **4041.216753** | **6.00** | **7.49** | **11.41** | **0 / 211** |

¹ Electrons per second in the two-pixel aperture with a fitted sky plane. Expected loss uses the Gaia depth, [TIC color conversion](https://arxiv.org/abs/1905.10694), [TESS count-rate scale](https://heasarc.gsfc.nasa.gov/docs/tess/faq.html) and the preselected Gaussian width of 0.9 pixel.

The score is the weakest contrast across two apertures, two sky estimates and two reference intervals. It uses the larger of empirical scatter and typical propagated uncertainty. Adjacent exposures can be correlated. The score is a ranking statistic. The [control boxes](trials.csv.gz) step by six hours, excluding the central day on each side. Their reference intervals can overlap, so zero stronger controls gives a finite-sample ranking and does not imply zero false-alarm probability.

### Which visits meet the sky criteria?

| Sector | Raw sky / limit | Absolute change / limit | Plane centroid to target / neighbor | Median-sky centroid to target / neighbor | Decision |
|---:|---:|---:|---:|---:|---|
| 89 | 76.651 / 76.587 | 0.087 / 0.412 | 0.088 / 0.555 | 0.078 / 0.567 | Above sky limit |
| 97 | 270.085 / 96.767 | 3.546 / 10.395 | 0.064 / 0.689 | 0.059 / 0.687 | Above sky limit |
| **98** | **84.472 / 102.661** | **0.051 / 13.970** | **0.216 / 0.816** | **0.197 / 0.800** | **Pass** |

Sky units are electrons per second per pixel. The limits are the control median of the raw level and the 75th percentile of the absolute change from the flanks. Sector 89 misses the first limit by only 0.064, so its status is sensitive to that threshold. Sector 97 shows a steep background trend. Its sky change statistic uses the **mean of two flank medians**, which can cancel a nearly linear trend.

Distances are in pixels. Both reductions favored the target over [TIC 375033107](../sky/tic.csv), 13″ away. The [earlier resolved Gaia comparison](../sky/blends.csv) found the neighbor steady near the original loss. The two reductions here share pixels. A subpixel companion can remain unresolved.

### Injection check

We added the predicted four-hour loss to each supported control, retaining the actual errors, backgrounds, coverage and quality decisions. Repeating the sky subtraction, depth, timing and position checks recovered 50/50, 97/99 and 99/103 quiet control windows in the three sectors. Without injection, 0/252 quiet controls passed. Across all backgrounds, [246/512](power.csv) injections passed the full rule. The strict sky filter excludes many opportunities. This measures sensitivity to the specified box and approximate image profile.

The repetition and location support an ordinary eclipse on this line of sight. A repeating interval alone does not establish a unique orbital period, identify the eclipsing components or exclude a blend.

## Reproduce

From the repository root with [the pinned packages](../../requirements.txt), run the offline verification.

```sh
OPENBLAS_NUM_THREADS=1 python isolated/late/verify.py
```

The check uses [retained cadences and difference images](measurements.npz), [file identifiers](files.csv) and the [TESS trajectory](../../footprints/vectors.csv). It recomputes the scores, centroids, control ranks and recovery without importing the measurement code. For a live refresh run the following in this directory.

```sh
export OPENBLAS_NUM_THREADS=1
python fetch.py
python reduce.py
python measure.py
python plot.py
python verify.py --zips
```

The ZIP check also verifies FITS hashes, sky coordinates, quality masks, time correction, aperture extraction and pixel stacks. Optional geometry regeneration uses `python geometry.py` with `tess-point==0.9.5.post1` and the [MIT schedule](https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv) stored here for the relevant dates. Data from NASA TESS, MAST, ESA Gaia and DPAC.
