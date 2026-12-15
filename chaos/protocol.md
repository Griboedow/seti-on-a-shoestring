# Does a changing radio envelope arrive in pairs?

## Decision before viewing the high-time samples

The previous [HD 219134](../eight/protocol.md) and [Ma candidate](../offcheck/design.md) tests inspected fine-frequency spectra. We use only their pointing lists. Header and index checks established that the [Breakthrough Listen archive](https://seti.berkeley.edu/opendata) has matching high-time products. These are previously selected fields. There is no population inference.

[Harp et al.](https://arxiv.org/abs/1506.00055) searched for autocorrelations. [setiQuest](https://www.seti.org/media/w1ng4sgh/memo93-aspl-setiquest-fr-v10.pdf) studied correlations of successive symbols. [DCSK](https://arxiv.org/abs/1303.3177) sends a reference, then a signed copy. Detection of power erases the sign. A changing, resolved intensity envelope can still yield **AA BB CC**, with A, B and C different. The new prediction is a peak specifically in the *alternation* of matched and unmatched halves, with weaker neighbours in delay, no comparable second copy one symbol later, and a repeat in the same frequency tile and at the same clock in new visits to the same star. A conventional repeated waveform could pass. This does not identify chaos or decode bits.

## Fixed sample

- Use the 48 scans in eight/archive.csv and the 36 distinct scans in offcheck/archive_index.csv, dropping duplicate MLc5 and MLc8 pointings. Require a matching GBT high-time file, source, start time within 2.1 s, 349.525333 µs sampling and the same descending frequency grid. Retain all six stars. HIP 13402 has two dates and HIP 114622 has eight. Record missing products or unusable cells without substitution.
- Take rows 2048k through 2048k + 2047 at k = 64, 160, 256, 352, columns 1024 through 1535, zero based, in each file. These short windows in the same 187.5 MHz band cover four separate times per scan. Use 32 fixed groups of 16 adjacent channels. No search over start times, dispersion or frequency offsets.
- In each window exclude channels with zero median absolute deviation, non-finite data or at least 5% of samples at either 8-bit rail (0 or 255 combined). Require at least 12 usable channels per group. Centre and scale each by median and 1.4826 times median absolute deviation, clip at ±5, average the surviving channels, centre and scale to unit rms. A constant average is unusable. Report actual coverage. A passing channel mask does not establish a clean sky.

## Score and forecast

For half-length L = 8, 16, 32 or 64 samples, compute the product of the standardized envelope at t and t + d. Use t from 0 to 2048 − 2L − 1. Let A(d) be the mean product and M(d) the modulus of its Fourier coefficient at 1/(2L) cycles per sample, normalized by the number of terms. This permits an unknown symbol phase in each window. Score a window by the smaller of

1. M(L) − [M(L−1) + M(L+1)]/2, requiring a sharp alternating match,
2. A(L) − max(0, A(2L)), requiring a positive match stronger than a full-symbol repeat.

Take the median over four windows per scan, requiring at least three. In each six-scan sequence use **only scans 0 and 1** for selection, and reserve 2–5 for validation. Pair each target scan with the following comparison. For each star freeze one of 128 tile/lag cells maximizing the median paired difference across discovery dates, ties in increasing tile then lag order. Require complete pairs across the respective dates. Save the six choices and input hashes before evaluating validation powers.

For each fixed prediction require all of the following in validation.

- Positive median target score and strictly positive target minus comparison in at least 75% of the scan pairs.
- Rank first for both median target and median paired difference among at least 120 eligible cells. Count ties against the prediction. The median comparison score must rank below the top five. A missing prediction fails. These are descriptive gates. Channels, lags, dates and terrestrial interference are not exchangeable.
- Inspect passing cases for broadband interference, one-window domination and comparison leakage before any interpretation. Even a complete pass would need independent localization.

## Sensitivity

Test the full selection and validation rules after injecting changing pairs in one tile into target envelopes at 0.25, 0.5, 1 and 2 times the measured rms, before final unit normalization. Randomize phase. Include non-chaotic copied noise, unpaired noise and the same copied modulation in both directions. Report recovered injected coordinates separately from an unrelated winner. These tests are conditional on a resolved, nearly clock-matched envelope and usable channels. They cannot bound transmitter power, phase-only links, rare bursts or unresolved waveforms.
