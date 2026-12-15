# MeerKAT intensity windows

The [Thousand Pulsar Array single-pulse census](https://doi.org/10.5281/zenodo.18980772) by Michael Keith, Patrick Weltevrede, Aris Karastergiou and Simon Johnston (2026) is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Keith et al.](https://arxiv.org/abs/2606.10807) describe the survey and processing. The files here give our selection, metadata, checksums and four derived Stokes I means per rotation.

## Selection before decoding

Use the [12 ZIP central directories](../../data/archives.csv) for the 1284 MHz single-pulse product. Exclude J0835-4510 and J0953+0755, the [first 192 pulsars](../../data/sample.csv) and [all 80 long records](../../deep/data/sample.csv), including earlier quality exclusions. Keep every remaining source with 1,024 to 2,047 rotations. Rotation indices in each file name must cover zero through the last index without gaps or duplicates. The range for one observation extends from the first local ZIP header through the final required member, including pipeline metadata. All byte and gate ranges use an inclusive start and exclusive end.

The [665 observations](sample.csv) span 733,052 rotations in 2,868 bundles from May 2019 to September 2020. Actual lengths run from 1,025 to 2,039 rotations. There are 434 observations with at most 1,050 rotations. This duration-selected sample does not represent a uniform sky survey.

Three names also appear in unrelated repository work. The [Arecibo scintillation analysis](../../../chaos/scintillation/methods.md) used J0837+0610 (B0834+06). The [field](../../../chaos/pulsar_field/README.md), [increment](../../../chaos/pulsar_map/README.md) and [sector](../../../chaos/sector_pulsar/README.md) analyses used Dwingeloo voltages from [J1645-0317 (B1642-03)](https://www.aanda.org/articles/aa/pdf/2020/03/aa36829-19.pdf#page=7). A Green Bank diagnostic pointing labeled J1239+2453 occurs in the [clock census](../../../fastdrift/clock_census.csv). These are separate observations from the MeerKAT stacks used here.

## Data products

[The catalog](catalog.csv) records the source identity, observation time, raw SHA-256, native quality checks, median rotation period in seconds, original phase masks and a digest for each retained array. [The gate table](gates.csv) records all selected sources and any exclusions. The [protocol](../protocol.md) requires native 1,024-bin IQUV profiles, finite calibrated values, positive channel weights and successive rotation intervals within 1% of their median. We check ZIP sizes and CRCs, PSRFITS dimensions, metadata, bundle order and rotation counts. We apply the per-rotation scale and offset in float32 separately to each Stokes component.

The [original gate algorithm](../../response/extract.py) uses the survey phase masks alone. Each eligible key in [windows.npz](windows.npz) is a pulsar name, sorted lexicographically. Its array has one row per rotation and four columns in order of pulse, baseline, early and late. Entries are means in float64 over the indicated bins of calibrated Stokes I. The `gate_sha256` digest covers the C-order bytes of the little-endian float64 array. We retain all rotations, including nulls. The search applies its own segment boundaries.

All 665 stacks passed the native quality checks. Four lacked a valid baseline before the pulse and four lacked a valid pair of later windows. The remaining 657 contain 723,067 rotations (about 137.30 hours). The search uses 5,513 complete segments of 128 rotations, or 705,664 rotations (about 134.85 hours). We estimate elapsed time by multiplying each source’s rotation count by its measured median period.

## Reproduction

Use the [project environment](../../../requirements.txt) and run from this directory. The offline audit checks source identities, masks, gate bounds, array dimensions, finite values and per-source array digests.

```text
python verify.py
```

To reconstruct the data from the public archive or verify a previous reconstruction, run the following in order.

```text
python sampling.py
python fetch.py
python reduce.py
python verify.py ../scratch/meer
```

The cache defaults to `../scratch/meer`. An explicit cache directory can be passed as the first argument of each script. `sampling.py` verifies the central-directory hashes. `fetch.py` retrieves 5,877,370,874 bytes, resumes partial downloads, pauses workers on a rate limit and checks the raw digests. It defaults to four workers and accepts the worker count as its second argument. The initial download used six. The replay script also spaces request starts by at least 0.6 seconds. The reduction can start while fetching with `python reduce.py --watch`. It processes one source in memory at a time and stores only the four means per rotation. If the published tables or arrays already exist, the scripts compare the rebuilt products with them. A cache path passed to `verify.py` also verifies all raw SHA-256 digests.
