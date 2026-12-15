# Can we cancel ordinary planetary phase curves?

[Results and plots](findings.md) · [Observing schedules](predictions.csv) · [Tests on other fields in the light curves](channels.csv)

We look for light that depends on the positions of two planets at once. The [frozen design](protocol.md) explains the four-time difference, the test geometry and the later checks. The [initial sample](planets.csv) and [transit masks](mask.csv) were published before the first light curve retrieval.

## Reproduction

Use Python with NumPy, pandas, requests and Astropy. Run from this directory. The long-cadence products are in [MAST's public archive](https://registry.opendata.aws/stpubdata/). The programs cache a subset of each FITS table in the ignored local scratch directory. The original filenames, lengths and SHA-256 digests are recorded by split. No cloud account is required.

1. The supplied CSV files are the frozen cohort. To rebuild them, use the NASA Exoplanet Archive cumulative table and the [query and digest](../transits/manifest.json) from our earlier work. Place the gzipped reply in the transits directory as koi.csv.gz and run `python sample.py`. The live catalog can change.
2. Run `python checks.py` to test the four-way cancellation, an isolated pulse, gaps, orientation and 160 direct comparisons to the FFT rotation statistic. Run `python quarters.py` and `python survey.py` for the first half. The survey supports `--watch` while the download runs.
3. Keep the ten directions, file hashes and code unchanged. Run `python quarters.py --late` and `python survey.py --late` for validation. The original campaign has a time limit. For later reproduction append `--replay` to both fetch commands, and run each survey after its download finishes.

## Implementation notes

The [download wrapper](quarters.py) adds the archive's alternate 2010009091648 timestamp for quarter 4. We discovered it in the file list for KIC 10587105 after fetching began. The [FITS primary header](https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0105/010587105/kplr010587105-2010009091648_llc.fits) identifies quarter 4, module 3 and channel 6. The original reader checks every file against the expected KIC and quarter. The two scoring procedures use the original masks and measurements.

We retain a regular grid of Kepler cadence numbers in each quarter. Missing timestamps are interpolated solely to predict where an alignment would have fallen. The four light measurements require real data at all contributing samples. We estimate the local median with 49 samples, at least seven usable points and a common transit and quality mask. We divide by 1.4826 times the median absolute deviation after subtraction. Interpolated control times require both bracketing samples. The two middle columns of each result refer to the transmitter's and receiver's phase matches respectively.

A quarter contributes a correlation of the visibility weights with the valid four-time differences and another of the squared weights with the valid-data mask. Computing both correlations by FFT gives every circular offset without moving any recorded data. We sample the same 9,999 offsets across all directions in each quarter at a star. A rotation with no usable data in the entire half scores zero. We record its incidence and require nonzero rotation scatter. The score for the population check averages the products of standardized scores over directions within a host, then equally over hosts.

The test is sensitive to recurring, sufficiently bright light at these approximate projected alignments. It cannot determine whether any particular civilization uses optical power transmission. Two degrees is a broad geometric tolerance. A real narrow beam could miss Earth in every observed alignment.
