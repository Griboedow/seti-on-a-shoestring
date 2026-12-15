# Record, calibration and replay

## Inputs

Derived from [CSIRO, Parkes P1009, collection 39725](https://doi.org/10.25919/5cd2a7f6e410f), copyright CSIRO 2019, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [collection metadata](https://data.csiro.au/dap/ws/v2/collections/39725) and [PSRDA catalogue](https://data.csiro.au/psrdavo/tap) identify the files. The middle of one hardware sub-band was selected before acquiring any signals. No prior Vela sample is reused.

| Product | Archive ID | Filename | Start on 2019-04-08 UTC | Samples per row | Sample time |
|---|---:|---|---|---:|---:|
| Switched reference | 2205388 | uwl_190408_055409_0.sf | 05:54:09 | 8,192 | 64 µs |
| Pulsar | 2205297 | uwl_190408_055757_0.sf | 05:57:57.000886 | 32,768 | 16 µs |

The header of each file occupies 25,920 bytes through the start of SUBINT. A row is 266,280 metadata bytes followed by a C-order unsigned-byte array of shape (samples, 4, 3328). At byte 40 in each row, DAT_FREQ is 13,312 big-endian doubles. The first 3,328 give the ascending 704.5–4031.5 MHz centers. DAT_WTS, DAT_OFFS and DAT_SCL are each 13,312 big-endian floats. Take the first 3,328 weights. Offsets and scales have shape (4,3328). Each product is (code − 127.5) × scale + offset. [The reader](archive.py) verifies the headers and the 0.524288 s row cadence, then uses columns 1568–1631. Catalog bandwidth and HISTORY fields alone would be misleading. The data are averaged correlations in the receiver's linear feed basis.

## Two stages before the test

The [initial plan](intake.md) used the first 0.524288 s of the reference. Only three of 32 channels per set passed. The signal contained narrow periodic spikes and the high-minus-low phase failed to repeat cleanly. The first row may include emission from the previous pointing. A 200 Hz disturbance was also evident. Neither explanation is uniquely established. We then [specified a new check](diode_check.md) using only row 100. It starts 52.4288 s into the same scan. Both sets supplied 29 channels and the half-record phase differences had RMS 5.03° and 6.08°. The median switched contrast was 1.001 times the mean contrast. Both halves had the expected positive sign. This is a relative instrumental correction, subject to the known limits of a [single reference](https://doi.org/10.1086/383187).

The [intensity pilot](pilot.json) used only AA and BB in the first 18,000 target samples. The aligned peak reached 16.64 robust deviations. Peak heights were 3.25 with the predicted sweep, 1.42 with no delay and 1.23 with reversed delay. We kept index 1,500 at 2304 MHz and the externally estimated 89,405.7 µs period. The science file's pulse number zero denotes the first fitted phase, without an absolute pulsar ephemeris. Its dispersion metadata and conventional assumptions do not establish sub-sample alignment.

The training group covers rotations 5–20. The two later groups cover 48–79 and 112–143. They do not overlap. Their first centers occur 4.315472 and 10.037440 s from the file start. These are separate transfers in the same 14.680064 s file. Three windows cross a row boundary. The original observation continued in other files.

Each group uses [the same reduction](reduce.py). Integer shifts from −89 to +93 ticks require 1,206 raw spectra per rotation to supply 1,024 common times. The 128 baseline readings precede a 448-sample blank and 448-sample test. A nominal time tick is 16 µs. A 7.168 ms test interval is only a fraction of the full rotation. Neither a full duty cycle nor a continuous coded waveform across rotations is measured.

## Files and reproduction

[Reference row 0](cal_ranges.json), [reference row 100](reference_ranges.json), [timing](timing_ranges.json) and [80 windows](observation_ranges.json) record the exact original byte ranges, URLs, source sizes and partial SHA-256 digests. Source headers and some metadata are shared. There are 119 unique ranges totaling 1,746,906,448 bytes. This is not a whole-file checksum. The downloader uses one stream, pauses between requests, caps throughput at 24 MiB/s and verifies HTTP 206 responses. Original ranges stay in ignored `scratch/`.

[The pilot reduction](pilots.npz) contains folded power and first-row switch diagnostics. [The later reference](reference.npz) contains per-channel differences and uncertainties, masks, split-phase offsets and the time series of median combined powers over the retained channels. [The pulsar reduction](profiles.npz) stores frequency-set means `x` and `off` as Q+iU, `bare_u` without the differential phase correction, `intensity`, endpoint counts, selected-channel masks and rotation numbers with center indices. All except masks and indices use axes (rotation, parity set, time). The complex and real profiles have single precision. Scores use double precision.

The [intake](intake.json), [initial results](pilot_lock.json), [calibration amendment](diode_plan.json), [second reference](reference_lock.json), [time windows](windows.json), [angular protocol](protocol.json), [receiver](implementation.json), [measurements](measurements.json) and [scores](results.json) have local SHA-256 checks. These provide integrity checks without an independent timestamp.

Use Python and NumPy from this directory. Keep assertions enabled.

* `python -B verify.py` checks all compact inputs, timing, masks and scores, verifies that future angles cannot affect the causal estimate, compares training forecasts to direct sums and repeats all simulations.
* For a fresh acquisition install Astropy and Requests as well. Run `python -B pilot.py --fetch`, `python -B reference.py` and `python -B collect.py`. Existing local ranges are reused. Then `python -B verify.py --raw` rechecks metadata, byte digests, calibration, reductions and selected direct per-channel calculations offline.
* `python -B reduce.py` and `python -B study.py` generate missing reductions and results against the recorded locks. `python -B figure.py` redraws the plot with Matplotlib.
