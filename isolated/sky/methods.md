# Reproduce the Gaia and TESS comparisons

The [count-first](../gaia/plan.md) and [visit-first](plan.md) samples are disjoint by Gaia source ID. The [last sector](../january/plan.md) uses the same samples. Run from the repository root with its Python dependencies plus PyArrow 27.0.0 and tess-point 0.9.5.post1. Keep generated caches inside the ignored study scratch directories.

## Local checks

```sh
python isolated/gaia/verify.py
python isolated/sky/verify.py
python isolated/sky/audit.py
python isolated/sky/test_frames.py
python isolated/sky/images_check.py
```

The [targeted verifier](../gaia/verify.py) reconstructs the sample from static records and checks every released epoch in the sample. The [regional verifier](verify.py) checks file intervals, exclusion, event membership, flags, colors and catalog counts for every retained series. It cannot reconstruct the rejected population from summary rows. That requires another bulk scan. [The instrument audit](audit.py) recomputes timed comparisons and seven-detector runs from the included measurements. [Image checks](images_check.py) verify cutout digests and repeat the plane-only photometry via the normal equations. [Synthetic tests](test_frames.py) cover sign, timing gaps, missing pixels, poor baselines, sky degeneracy and simultaneous field changes.

To remake the predictions, figures and scores from the small tables, use these commands.

```sh
export OPENBLAS_NUM_THREADS=1
python isolated/gaia/triggers.py
python isolated/gaia/trials.py
python isolated/gaia/coverage.py
python isolated/sky/identify.py
python isolated/january/forecast.py
python isolated/sky/plot.py
python isolated/gaia/plot.py
for sample in "" --targeted --january
do
    python isolated/sky/field.py $sample
    python isolated/sky/ccd_series.py $sample
    python isolated/sky/measure.py $sample
done
python isolated/sky/strips.py
python isolated/sky/power.py
```

Time columns use TCB days from JD 2455197.5 for Gaia and TDB days from JD 2457000 for the barycentric and spacecraft times. Before the [JPL trajectory](../../footprints/vectors.csv) starts there is no spacecraft time and no TESS coverage. A zero sector denotes a time outside the tested intervals, a zero camera denotes no predicted chip. An orbit interval alone does not guarantee a usable image.

## New archive run

Use an empty scratch cache for a fresh scan. The archived tables and lists preserve the release and the delivery split. These commands require several GB of public downloads. The static queries and bulk files are slow, particularly the separate ESA DataLink requests.

```sh
python isolated/gaia/archive.py --select
python isolated/sky/scan.py
python isolated/gaia/fill.py --locate --fetch
python isolated/gaia/archive.py
python isolated/sky/catalog.py
python isolated/sky/identify.py
python isolated/sky/neighbors.py
```

[Bulk reads](bulk.py) request only the required Parquet column chunks. The SHA-256 in [files.csv](files.csv) and [tables.csv](tables.csv) covers the ordered manifest of offsets, lengths and segment digests, including the footer. For supplemental [targeted files](../gaia/pieces.csv) we record the source intervals of individual row groups. DataLink and Parquet [overlap checks](../gaia/overlap.csv) use exact IDs and flags, float32 flux equality and a tight tolerance on times. The FITS hashes in [batches.csv](../gaia/batches.csv) describe cached input files, including locally serialized Parquet rows labeled BULK. A regenerated FITS container can have a different hash.

Rerun the predictions above before retrieving images. Verify the frozen ranks, then use the following loop in place of its local counterpart.

```sh
for sample in "" --targeted --january
do
    python isolated/sky/field.py --fetch $sample
    python isolated/sky/ccd_series.py --fetch $sample
    python isolated/sky/cutouts.py $sample
    python isolated/sky/measure.py $sample
done
```

## Interpretation

* [Field comparisons](field.py) are restricted to each target's ESA row group. This can leave only part of the ±15 s or ±60 s interval. The event and comparison stars share one exposure system. The wide interval contains the narrow one.
* [Detector bounds](ccd_series.py) use the quoted errors as fixed margins. ESA warns that [epoch photometry errors need renormalization](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#ErrorsEpochPhotometry). No Gaussian probabilities follow from these scores. The raw selection uses empirical scatter. PhotPipe bit 7 rejects data from the source mean. Bit 6 signals earlier filtering. On CCD row 4 there is no AF9 measurement.
* [TESS cutouts](cutouts.py) use the MAST sector WCS. The index is the zero-based row of the TESScut light curve. A cube of −1 means no product. The image digest hashes flux, uncertainty, position, fixed offsets, exposure endpoints, time, index, quality and mask per row in the [specified order](frames.py). The frame axis runs from −6 to +6. Missing times or unusable centers never count as non-detections.
* [Photometry](measure.py) compares the center with the dimmer of two side medians. A positive score means missing light. Noise combines the quoted pixel errors and background-fit covariance, with the empirical side scatter as a floor. A finite-baseline factor inflates it. The two reductions share pixels. Shared systematics and source confusion remain possible. A sub-pixel centroid matters only for a significant residual.
* In [duration estimates](power.py) assume missing light scales linearly with the fraction of a 1,800 s exposure covered. For each reduction interpolate between the unmodified score and the injected full-duration score. Take the longer interval required to reach five. Estimates above 1,800 s indicate inadequate sensitivity in that frame. Zero means the threshold was already reached. The 30 s column scales the weaker full-frame gain by the per-detector floor relative to the measured depth and by 30/1,800. These are sensitivity estimates, independent of any binary period or detection rate.

## Longer windows and resolved neighbors

After the first test use the archived [predictions](hours.md) and [neighbor choices](blends.md). The [MAST and VizieR cross-match](crossmatch.py) uses the network or its cache. It supplies [aliases, search radii and response digests](names.csv). Use the archived tables to preserve these catalog versions. The following commands run locally.

```sh
python isolated/sky/renormalize.py
python isolated/sky/hours.py
python isolated/sky/blends.py
python isolated/sky/matches.py
python isolated/sky/independent.py
```

With the original cutouts in the cache use `hours.py --extract` to reconstruct the windows, `blends.py --wcs` to recompute detector positions and `independent.py --zips` to replay the time, quality, flux and uncertainty checks from the downloaded FITS files. The latter checks all 100 windows and 239 profile samples. These tests use the same exposures with different code.

The [adjusted margins](corrected.csv) are a sensitivity check. We estimate CCD magnitude from the catalog G magnitude minus 2.5 times the base-10 logarithm of CCD rate divided by baseline. We linearly interpolate the [extra error in flux](AdditionalErrorsGccd.csv) and combine it with the original error in quadrature. This approximation preserves the original flags. See D. W. Evans et al., *Gaia Data Release 4. Photometric calibrations and catalogue*, and [Gaia DR4 coefficients for photometric error renormalisation](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization).

This product makes use of public data provided by ESA/Gaia/DPAC/CU5 and prepared by Saad Ahmed and Dafydd Wyn Evans. We acknowledge [ESA's Gaia mission](https://www.esa.int/Science_Exploration/Space_Science/Gaia), the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), the [Gaia data license](https://www.cosmos.esa.int/web/gaia-users/license), NASA's TESS mission and [MAST TESScut](https://mast.stsci.edu/tesscut/).
