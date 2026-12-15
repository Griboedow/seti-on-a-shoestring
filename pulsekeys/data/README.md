# Shared MeerKAT sample

Both tests use the same [Thousand Pulsar Array Single Pulse Census Data](https://doi.org/10.5281/zenodo.18980772) from Michael Keith, Patrick Weltevrede, Aris Karastergiou and Simon Johnston (2026), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Keith et al.](https://arxiv.org/abs/2606.10807) describe the survey, processing and interference excision. This repository contains derived tables, masks and reduced measurements. The original profiles can be recovered by byte range.

## Selection before measuring signals

The frame uses the 1284 MHz single-pulse products in each of the 12 ZIP archives. Only the ZIP directories were needed to make the selection. We excluded J0835-4510 and J0953+0755, which informed the pilot. We required 768 to 1,536 rotations according to the final bundle filename and at most 14,000,000 bytes for the contiguous range covering the pulse bundles through the metadata. These limits give roughly comparable exposure and bound the transfer. If a pulsar has more than one suitable observation in an archive, we keep the earliest by UTC.

Of 854 eligible pulsars, we selected 16 per archive, taking the lowest SHA-256 digests of the UTF-8 string `tpa-expansion-v1/` followed by the exact pulsar name. This samples across right ascension in archive order. It does not give a uniform sky sample or a complete census. No measured pulse statistic informed selection. The resulting 192 sources span 204,849 rotations in 1,643,894,921 compressed bytes. All 192 stacks passed the shared quality checks. Their complete rotations correspond to about 36.87 hours of summed observing time before applying the gate and exposure rules of each analysis.

| Table | Contents |
| --- | --- |
| [archives.csv](archives.csv) | Source URLs, full ZIP sizes, author-supplied archive checksums, and SHA-256 of each downloaded central directory |
| [eligible.csv](eligible.csv) | Eligible observations, range offsets and nominal rotation counts |
| [sample.csv](sample.csv) | Frozen selection with within-archive ranks |
| [catalog.csv](catalog.csv) | SHA-256 of each original byte range, quality checks, pulse windows and measured rotation intervals |

The start offset is inclusive and the end offset exclusive. Whole-archive MD5 values come from Zenodo. We checked the partial downloads with separate SHA-256 digests and member CRCs. Pulse windows are the archive phase fractions and may wrap through zero. The measured period is the median interval between consecutive subintegration centers, in seconds.

## Reproduction

Run these commands from this directory. The offline selection audit uses the standard library. The raw replay needs NumPy and Astropy from [the project environment](../../requirements.txt). Set the cache path to any location outside the repository.

```text
python verify.py
python fetch.py D:/data/tpa
python census.py D:/data/tpa
python verify.py D:/data/tpa
```

The fetcher resumes validated files and retries temporary HTTP errors. Each range is one small part of a multi-gigabyte ZIP. To audit the selection against the original ZIP directories, also run `python sampling.py D:/data/tpa`. This uses approximately 22 MB of additional metadata and compares its result with the frozen tables.

The reader checks source and date, ZIP layout, bundle sequence, IQUV dimensions, positive channel weights, finite samples, rotation count, and contiguous timestamps within 1% of the median interval. It applies the PSRFITS scale and offset separately to each Stokes component of each rotation. The output has shape `(rotations, 4, 1024)` in I, Q, U, V order. The pipeline has already averaged over radio frequency. Each time bin is a fraction of one rotation. A common absolute symbol duration or separate channel phases cannot be recovered from these profiles.
