# Long MeerKAT observations

This independent sample uses the [Thousand Pulsar Array Single Pulse Census Data](https://doi.org/10.5281/zenodo.18980772) of Michael Keith, Patrick Weltevrede, Aris Karastergiou and Simon Johnston (2026), released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Keith et al.](https://arxiv.org/abs/2606.10807) describe calibration, radio interference excision and pulse processing. The files here contain a derived selection, archive ranges, checksums and phase-window metadata. The two analysis folders contain the reduced measurements.

## Frozen selection

The twelve [archive directories](../../data/archives.csv) contain 1,174 distinct pulsars in the 1284 MHz single-pulse product. None has a second observation in this product. Leave out the [first 192 pulsars](../../data/sample.csv) and the two pilot sources J0835-4510 and J0953+0755. Take every remaining record with at least 2,048 consecutive rotation indices. No signal statistic or source brightness enters this selection.

The [80 selected sources](sample.csv) span 500,912 rotations in 1,978 PSRFITS bundles from May 2019 to August 2020. Stack lengths range from 2,048 to 58,149 rotations. This favors short spin periods at a given observing duration. The sample does not estimate the prevalence of signals across the sky.

The [shared checks](catalog.csv) accepted 79 stacks with 495,269 rotations, equivalent to approximately 26.54 hours before the analysis-specific cuts. J1913+1011 has 512 phase bins per rotation in all 22 bundles. We excluded its 5,643 rotations because both frozen protocols require 1,024 native bins.

Ten stacks have bundles stored out of chronological order. In three of those, the metadata file also precedes the final stored bundle. For each pulsar the range begins at the first included local ZIP header and ends just past the last included member, considering both profiles and metadata. Start offsets are inclusive and end offsets exclusive. The loader places each bundle at the rotation indices in its filename. It checks full coverage without overlap and requires successive time intervals to agree with their median within 1%.

## Reproduction

Run from this directory. The standard-library audit reads the [catalog](catalog.csv) and selection tables without network access.

```text
python verify.py
```

To reconstruct the original measurements, use the [project environment](../../../requirements.txt) and run these commands in sequence. The first is optional and verifies selection using the 12 ZIP central directories. The default cache is `../scratch/meer`. An explicit cache directory can be passed as the first argument of each script.

```text
python sampling.py
python fetch.py
python census.py
python verify.py ../scratch/meer
```

The archive ranges total 3,958,151,818 bytes. Cache about 13 GB for the ranges and decoded files. The fetcher resumes partial ranges, requests at most 24 MiB at a time and checks completed ranges against their SHA-256 values. It defaults to four workers. The original acquisition used six. The loader also verifies each ZIP member's CRC, identity, exposure, positive channel weights, finite values, IQUV dimensions, timestamps and archive windows. It applies the supplied PSRFITS scales and offsets separately per rotation and Stokes component.

`read_stack(name, cache)` returns a read-only float32 memory map in rotation, Stokes I/Q/U/V and 1,024-bin pulse phase order, plus the pipeline metadata. Phase windows may wrap through zero. The measured period in seconds is the median interval between consecutive subintegration centers. The data are frequency-averaged. Separate channel phases are unavailable. The estimated time represented by all rotations precedes the analysis-specific cuts.
