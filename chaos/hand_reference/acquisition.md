# How to recover paired voltages

The source is Nikhil Mahajan, *PSR B1937+21 Giant Pulse Baseband Data Release*, v1, [Zenodo 7901384](https://doi.org/10.5281/zenodo.7901384), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [data paper](https://arxiv.org/pdf/2305.13274) reports 9,627 and 3,398 detections on MJD 58245 and 58298. They are selected, aligned snippets of giant pulses. They do not form a continuous record of every rotation. The paper describes bandpass treatment, coherent dedispersion and corrections for relative delay between the circular hands. No further instrumental phase calibration or assignment of absolute handedness is made here.

## Byte coverage

The [45,886,898,265-byte ZIP](https://zenodo.org/records/7901384/files/B1937GPs.zip) contains a separate DEFLATE stream per date and frequency. The [archive API](https://zenodo.org/api/records/7901384) lists the same payload. Random access to late events requires replaying each stream from its beginning. We use 302, 311.375, 320.75, 327, 333.25, 342.625, 352 and 355.125 MHz, all with 3.125 MHz bandwidth.

* The [range ledger](ranges.csv) identifies absolute starting offsets in bytes, sizes, SHA-256 hashes and previous studies supplying each range. The 8,192-byte directory and 316 earlier spans total 3,950,008,192 bytes. At 327 and 352 MHz the [reference-age cache](../reference_age/cache.py) includes the [later extension](../differential_tail/get_ranges.py), for 49 spans per member. The [other six bands](../band_diversity/ranges.py) have ten earlier spans each. We verify earlier hashes before acquisition and leave those caches unchanged.
* The 136 additional ranges total 6,190,452,264 bytes. The downloader validates HTTP 206 and the exact range and archive size. It resumes partial reads, retries failures with backoff and alternates between Zenodo's file and API endpoints. Range files are stored only under ignored `scratch/`.
* On MJD 58245 we keep a 637,500,000-byte prefix of each member, including its 65-byte local header. Those prefixes carry SHA-256 receipts. On MJD 58298 we include all eight members up to their exact compressed ends and check the uncompressed length, ZIP CRC32 and [published MD5](https://zenodo.org/records/7901384/files/md5_checksums.txt). We cannot check the complete first-date members or the full ZIP digest from partial data.

## Time and window checks

[gather.py](gather.py) streams numeric buffers with `pickletools.genops`, without executing serialized objects. Each record has 12,500 complex64 samples per circular hand at 320 ns spacing. Each hand is kept separately. We check that UTC start times agree exactly across the eight bands through index 3393 inclusive on both dates. The time is in seconds since midnight on the indicated MJD, from the two stored parts of the Julian date. The time axis is strictly increasing.

With the [earlier reference origin](../parallel_reference/reduction.py) 400 µs after snippet start, the three 160 µs windows use zero-based half-open sample indices 1250–1750 for the prompt, 2650–3150 for the late signal and 150–650 for the earlier comparison. Where earlier local arrays are available, the reader compares all overlapping slices and their times sample for sample with the previous three studies. No frame is assigned and no pulse or hand is selected in the reader.

| Section | Included indices | Neighbor timestamps only | Events per date |
|---|---|---|---:|
| Development | 640–2559 | 639, 2560 | 1,920 |
| Confirmation | 3201–3392 | 3200, 3393 | 192 |

Development shares events at 327 and 352 MHz with earlier studies. The other six bands were previously used only up to index 639 with 640 as a boundary. The last earlier two-band test used events through index 3199 and the timestamp at 3200. The current confirmation intervals are new at all eight frequencies. None of the eight frequency streams or two hands represents another observing date.

## Reproduction

Run in this directory with Python, NumPy and requests. With the earlier compressed caches available, run `python gather.py --fetch` to fetch the additional spans and write the ignored window cache. On a clean checkout the previous ranges can be restored first with `python ../reference_age/cache.py`, `python ../differential_tail/get_ranges.py` and `python ../band_diversity/ranges.py` in that order. The earlier caches are read-only inputs to the new scripts.

Use `python gather.py --audit` for the offline receipt checks without any recordings. Run `python gather.py` to regenerate the windows offline from the compressed ranges. [acquire_lock.json](acquire_lock.json) records the source code, byte ledger, frozen plan and hashes of each time and window array. The arrays themselves are local.

`gather.inputs(day, section)` returns a timestamp vector with one outside neighbor on either side and complex64 windows with axes event, interval, frequency, circular hand and sample. The shapes are (1922,) and (1920, 3, 8, 2, 500) for development and (194,) and (192, 3, 8, 2, 500) for confirmation. Passing `raw=True` checks and decodes that date's compressed spans again offline, including comparisons to saved windows where present.
