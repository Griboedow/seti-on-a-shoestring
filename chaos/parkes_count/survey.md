# Parkes record and time axis

[Dawson et al. (2022), section 2](https://arxiv.org/pdf/2201.05763v1) identify the Parkes observation by source, date, project, receiver band and backend. The [archive](https://doi.org/10.25919/5da6f31a8ac95) lists two matching PDFB4 files in collection 41535. A concurrent HIPSR recording has a different channel grid and is excluded. The [earlier paired data](../paired_pulses/survey.md) came from the paper's figures. These files supply an independent reduction of the Parkes side of that same observation. No raw FAST data enter this check.

| [CSIRO archive](https://data.csiro.au/psrdavo/tap) record | Raw PSRFITS file | Bytes | Rows | Start in seconds past UTC midnight |
|---|---|---:|---:|---:|
| 2292316 | [t190925_020311.sf](https://data.csiro.au/dap/ws/v2/collections/41535/downloadfile?fileName=raw/t190925_020311.sf) | 1,871,179,200 | 6,867 | 7410.000000265427 |
| 2292348 | [t190925_020311_1.sf](https://data.csiro.au/dap/ws/v2/collections/41535/downloadfile?fileName=raw/t190925_020311_1.sf) | 355,893,120 | 1,306 | 8310.071423929185 |

## Timing

Use `STT_IMJD=58751` (2019-09-25 UTC), `STT_SMJD` and `STT_OFFS` for the file starts. The first header's `DATE-OBS` says 02:03:20 and the paper names 02:03:11. The sample clock starts near 02:03:30. Treat that discrepancy as an absolute-time uncertainty. The requested scan length of 1,200 seconds exceeds the recorded **1,071.251456 seconds**.

Each search-mode row contains 2,048 samples at 64 µs apiece. The midpoint `OFFS_SUB` restarts at 0.065536 s in each file. For sample j within a row, its center in seconds from that file's start is `OFFS_SUB - TSUBINT / 2 + (j + 0.5) * TBIN`. The second file's `NSUBOFFS=6867` gives the preceding row count. The second start already includes those rows. The difference between the second epoch and the extrapolated end of the first file is −0.336 µs (0.0053 sample). Header agreement tests the declared cadence. It cannot certify an absolute clock or rule out dropped or duplicated samples upstream of the recorder.

Across all 8,173 rows, the largest difference between the recorded and expected row midpoint is 1.14 × 10⁻¹³ s. Both files report the full row count in `NSTOT` when expressed in samples, for 16,738,304 samples in total. Every channel weight is one. All scale factors are finite, positive and constant per channel across both files. The vector of offsets changes at every consecutive pair of rows within each file. Weights alone therefore cannot rule out interference or remove reference changes.

## Byte layout

The `SUBINT` binary table starts at byte 28,800. Each row has 272,484 bytes. All offsets are zero-based and relative to the row start.

| Field | Offset | Representation |
|---|---:|---|
| `TSUBINT`, `OFFS_SUB` | 8, 16 | Big-endian float64, seconds |
| `AUX_DM` | 84 | Big-endian float64 |
| `DAT_FREQ` | 100 | 512 big-endian float64 channel centers in MHz |
| `DAT_WTS`, `DAT_OFFS`, `DAT_SCL` | 4,196, 6,244, 8,292 | 512 big-endian float32 values each |
| `DATA` | 10,340 | 262,144 bytes, 128 bytes per spectrum |

These are detected, summed `AA+BB` powers in `SEARCH` mode with one polarization product and one phase bin. No complex field survives. The [PSRFITS convention](https://developer.skao.int/projects/ska-pst/en/main/data_products/data_formats/psrfits_files.html) and [PRESTO reader](https://github.com/scottransom/presto/blob/master/python/presto/psrfits.py) place the four unsigned values in a byte at shifts 6, 4, 2 and 0, with channel varying fastest. Unpack before reshaping to (2,048, 512). The stored `TDIM20=(512,1,512)` describes packed bytes. The conventional reconstruction is `(code - 1.5) * DAT_SCL + DAT_OFFS`. Row-dependent reference spectra can cause steps when applied directly. The [protocol](protocol.md) uses sums of codes within each byte and a local baseline, leaving the result in instrument units and making within-byte ordering irrelevant.

Channel centers decrease from 1496.5 to 1241 MHz in 0.5 MHz steps. The history gives `DEDISP=0`, `DDS_MTHD=NONE`, and `DM=0`. These describe processing. The `SUBINT` dispersion field is a placeholder. For the [independently published dispersion measure](https://arxiv.org/pdf/2109.08500) of 2.97052 pc cm⁻³, the full-band delay from the highest to the lowest channel is about 2.499 ms, or 39.05 samples. Align the later low-frequency powers to the earlier high-frequency ones without circular wrap.

## Reproduction

Run `python archive.py --fetch` with NumPy, Astropy and requests. The downloader writes only to ignored `scratch/`, requests one range of at most 64 MiB at a time, caps the read rate at 24 MiB/s and waits a second between ranges. It resumes partial files, checks byte ranges and validates each complete file against the service's Base64 `x-amz-meta-md5chksum` and the SHA-256 digest recorded in [archive.py](archive.py). The multipart ETag is unsuitable as a whole-file digest. Run `python archive.py` for the offline integrity and row-metadata checks. Neither operation measures a pulse.
