# Intensity windows for the interval test

We derived the measurements from the [Thousand Pulsar Array single-pulse census](https://doi.org/10.5281/zenodo.18980772) of Michael Keith, Patrick Weltevrede, Aris Karastergiou and Simon Johnston (2026), released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Keith et al.](https://arxiv.org/abs/2606.10807) describe the survey and processing.

## Selection

Before decoding, we verified the [12 ZIP central directories](../../data/archives.csv) and selected every 1284 MHz observation with 512 to 1,023 consecutive rotation indices after removing the two pilots J0835-4510 and J0953+0755 and all [192](../../data/sample.csv), [80](../../deep/data/sample.csv) and [665](../../reference/data/sample.csv) earlier targets. Earlier exclusions remain ineligible. The [127 observations](sample.csv) span 83,457 rotations in 348 bundles from May 2019 to September 2020. Actual lengths run from 515 to 1,020 rotations with a median of 619. All ranges use an inclusive start and exclusive end.

One similar name warranted a check. The new J1846-0749 and the earlier J1846-07492 are distinct pulsars, also listed separately by [Ng et al.](https://academic.oup.com/mnras/article/496/3/2836/5856574). The first PSRFITS headers place them 2.91 arcminutes apart. The periods and dispersion measures below come from the archive pipeline metadata. The catalog uses the measured median rotation spacing instead.

| Source | J2000 right ascension | J2000 declination | Period (s) | Dispersion measure (pc cm⁻³) |
| --- | --- | --- | ---: | ---: |
| J1846-0749 | 18:46:19.740 | −07:49:21.400 | 0.35011 | 389.85 |
| J1846-07492 | 18:46:08.000 | −07:49:13.200 | 0.86138 | 191.284 |

## Measurements and exclusions

All 127 passed [native quality checks](../../reference/data/reduce.py). The decoder verifies member lengths and CRCs, identity, 1,024-bin IQUV dimensions, positive channel weights, finite calibrated values, complete rotation numbers and consecutive timestamp spacings within 1% of their median. We calibrated each rotation and Stokes component using PSRFITS scales and offsets in float32. Each output is a float64 mean of Stokes I over the specified phase bins.

The [original window algorithm](../../response/extract.py) found no valid baseline before the pulse in J1316-6232 and J1746-2856, and no valid pair after the pulse in J1721-3532. We kept every rotation of the other 124 pulsars, including nulls. Their 81,525 rotations represent approximately 29.23 hours. The [receiver](../protocol.md) takes the middle 28 of each complete 32, giving 69,664 measurements in 2,488 groups.

* [catalog.csv](catalog.csv) gives native quality, original phase masks, median period in seconds, raw SHA-256 and per-array SHA-256 digests. Array digests cover little-endian float64 bytes in C order.
* [gates.csv](gates.csv) lists every selected target, the gate bounds, any exclusion and the first control bin.
* [windows.npz](windows.npz) contains one array per eligible pulsar with columns for pulse, baseline, early and late. Keys are sorted by name and rows are chronological.
* [controls.npz](controls.npz) contains both pre-pulse windows in time order for all 124 eligible sources. For pulse start `a`, pick the start `s` nearest to `a − 192`, breaking ties toward the smaller index. Both `[s, s + 32)` and `[s + 96, s + 128)` must be entirely inside the off mask and end by `a − 16`. Overlap with the unused baseline is allowed. A missing control would leave the primary measurement eligible.

## Reproduction

Use the [project environment](../../../requirements.txt) and run from this directory. The offline audit checks selection, masks, bounds, array dimensions, finiteness and reduced digests. It enumerates control windows independently.

```text
python verify.py
```

To reconstruct the sample and measurements, run the following in order. The scripts compare existing tables and arrays to the rebuilt products.

```text
python sampling.py
python fetch.py
python reduce.py
python verify.py ../scratch/meer
```

Each script accepts a cache path as its first argument. The default cache is `../scratch/meer`. The [shared fetcher](../../reference/data/fetch.py) requests 669,631,860 bytes in total, resumes partial ranges, spaces requests across four workers and honors server rate limits. The reducer processes a single source in memory at a time. The final command verifies the raw SHA-256 digests as well.
