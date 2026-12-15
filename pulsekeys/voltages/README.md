# Do two triples point the same way?

**None of 26 Hipparcos stars passed.** The 128 μs polarization clock tested in a small ATA pilot gave 71,135 matches among 142,272 held-out words in new Green Bank Telescope recordings. That is 49.999%, versus 50.047% at the other packet phases. The mean advantage over other phases was 0.225 percentage points lower on target than off target (one-sided paired reference fraction 0.891).

For each pair of ordered triples we ask if the two determinants of the Q, U and V vectors have the same sign. Channels 0–2 choose an alignment for each block. Channels 3–5 test it. [Protocol](protocol.md) · [Per-star measurements](stars.csv) · [Per-block measurements](blocks.csv) · [Summary](results.json).

The smallest individual tail fraction, HIP 14633 at 0.0366, rose to 0.951 after correcting for 26 stars. Its excess changed from +3.04 to −0.48 percentage points on the second visit. No star met the 0.00625/26 threshold. The paired test had a separate 0.00625 allocation.

## Exposure and checks

The [input table](sample.csv) lists two target visits and two comparison visits per star, from 6 February to 4 March 2016. The 104 scans contributed 416 checked [byte ranges](ranges.csv) totaling 1,292,115,968 bytes. Four separated pieces per scan give 1.411 s on each star and the same off target, 36.678 s per direction across the sample. The six simultaneous 2.9296875 MHz channels cover only part of each 1406.25 MHz-centered file. The offset visits were roughly 2–3.2 degrees from the intended star. They use the same hardware at different times.

All 416 block headers passed the packet and format checks. The index timestamps precede the filename and header by one second for 103 scans and two seconds for one. The header times agree exactly with the filenames, including a midnight rollover. We used the index to order visits and the packet counter to identify blocks. Two degenerate comparison words were omitted at the selected phases.

The original decoder specifies the [channel stride](https://github.com/UCBerkeleySETI/gbt_seti/blob/f42056bea9b7e2ef94d5b7133b6cedd36b29cecb/src/guppi2spectra.c#L556-L559), [channel-major copy](https://github.com/UCBerkeleySETI/gbt_seti/blob/f42056bea9b7e2ef94d5b7133b6cedd36b29cecb/src/guppi2spectra.c#L848-L852), [quantization levels](https://github.com/UCBerkeleySETI/gbt_seti/blob/f42056bea9b7e2ef94d5b7133b6cedd36b29cecb/src/guppi2spectra.c#L595-L603) and [bit order](https://github.com/UCBerkeleySETI/gbt_seti/blob/f42056bea9b7e2ef94d5b7133b6cedd36b29cecb/src/guppi2spectra_gpu.cu#L98-L103). Each block holds 64 channels of 516,608 bytes, one byte per dual-polarization sample. No absolute calibration was available. Two-bit quantization, polarization leakage, dispersion, instrumental correlations and clocks outside the tested grid can reduce sensitivity or mimic structure. Phase rotations and whole-star label swaps are conditional diagnostics.

## Sensitivity

[Paired injections](injections.csv) into the eight HIP 116936 target blocks used the original OFF control. Every run drew fresh alignments, bits and directions. The carrier and background stayed fixed across runs, with the same power envelope in each pair. The added power was measured relative to mean dual-feed power per channel after decoding.

| Added power | Coded detections | Uncoded detections | Mean coded match |
|---:|---:|---:|---:|
| 5% | 0/24 | 0/24 | 49.93% |
| 10% | 1/24 | 0/24 | 53.02% |
| 25% | 24/24 | 0/24 | 74.50% |

These [recovery rates](sensitivity.csv) apply to a continuous synthetic transmission across six channels on the prescribed timing grid. Adding the field after decoding bypasses analog propagation and requantization. No flux or prevalence bound follows.

## Reproduction

Run `python verify.py` in this directory with the [repository environment](../../requirements.txt). It reproduces both tests from [saved counts](counts.npz), checks the input manifest and injection summaries, and verifies all 256 byte values, rotation invariance, direct determinants, the exact tail count and the voltage addition algebra on synthetic data. Counts are indexed by scan block, subslot, phase, channel half and statistic (matches, valid words, first positive, second positive).

For a full replay run `python fetch.py`, `python receiver.py --reduce`, then `python inject.py`. The fetch uses the archived HTTP byte ranges and checks the published SHA-256 digests of the downloaded portions. Full files were never downloaded. Set `VOLTAGE_CACHE` to reuse a separate disk cache. The offline verifier applies the selection again to the [compressed public index page](index.json.gz) saved from [Breakthrough Listen](https://seti.berkeley.edu/opendata/). [Selection metadata](selection.json) record the query and original digest. The live page may change.
