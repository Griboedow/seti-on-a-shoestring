# Data, checks and reproduction

## The earlier experiment

[Weisberg et al. (2005)](https://arxiv.org/pdf/astro-ph/0505231) used 32 phase bins per 455 ms period. Their note 14 specifies that the complete pulse fell in one bin. Its 14.2 ms width cannot determine how the gas responded to a smaller displacement inside that bin. The 1720 MHz integration was five hours, with optical-depth scatter about 0.01 per Hanning-smoothed channel (Table 1). The spectrum was formed by differencing on- and off-pulse powers, then normalizing to the mean pulsar level. Extended emission need not be absent between pulses.

An [ATOA](https://atoa.atnf.csiro.au/) position and date query identified [18 P470 files](P470.csv) for 5 September 2004 under J. Weisberg, including the 1720.4 and 1720.6 MHz tunings. The archive's sample RPFITS download redirected to an OPAL login. We used the original public [plot source](https://arxiv.org/src/astro-ph/0505231). [The reader](paper.py) extracts PGPLOT M1 marker coordinates directly from figure1.ps and figure3.ps. It never executes PostScript. Linear calibration uses three labelled velocity ticks and four intensity ticks on each panel. The inferred spacing is 0.3403 km/s at 1720 MHz and 0.3632 km/s at 1612 MHz, as expected from the 1953.125 Hz channels. Figure 3 repeats 399 Figure 1b samples within 0.058 km/s and 0.000056 in intensity ratio. The offline extract retains only the local fitting windows. Rounding the plotting coordinates and the baseline choice limit precision. The fit width includes smoothing and possible line blending.

At optical depth τ = −0.05 the unsaturated intensity gain is G = exp(−τ) ≈ 1.0513. After additive foreground removal, a change m in incident power in units of its mean produces mG transmitted and m(G−1) additional stimulated power. This assumes a fixed inversion and a fixed spectral shape. An observer measuring only the ratio to a simultaneous continuum would divide the common seed change away. Our modulation statistic instead compares the *absolute line excess* to a fixed file-mean continuum.

The [noise calculation](sensitivity.csv) propagates σ(τ) = 0.01 to σ(G) ≈ 0.0105. At one spectral element, a 1% seed change would give 0.049 times that noise in the additional line power. Under independent input noise smoothed by a three-channel Hanning filter, projecting onto the published 2 km/s Gaussian raises this to 0.064. An equal-duration second estimate adds a factor √2 to the uncertainty. These illustrative limits assume absolute calibration, a known line shape and a stable five-hour change. They do not measure symbol sensitivity. The observed local area of 813 Hz would dilute the extra signal to about 0.081% in a flat 1 MHz channel, assuming no additional features in the channel.

## Independent Parkes measurements

The [Parkes TAP service](https://data.csiro.au/psrdavo/tap) provided 14,315 raw metadata matches to the two name fragments, including aliases and calibrators. [Seven high-resolution collections used here](attribution.csv) belong to PX500. In the 1664 MHz / 128 MHz / 262144-channel configuration we found [2,336 exact target PSR records and 190 calibration records](high_resolution.csv) across three projects. A separate position query recovered all 14 chosen target files. These counts describe the archive index. Some files split a single observing run. The later [HI monitoring paper](https://arxiv.org/abs/2503.09139) describes simultaneous OH observations and [main-line work](https://arxiv.org/abs/2612.12456) describes the high-resolution setup. Our receiver, timing and frequency metadata come from the files. Dates here use UTC.

Di Li and colleagues, CSIRO, Parkes PX500, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [collection credits](attribution.csv) give the full creator names, versions and DOIs. The bundled products are our derived pulse profiles, fractional contrasts and summaries. We acknowledge the Wiradjuri people as the traditional owners of the land on which Murriyang, CSIRO's Parkes radio telescope, stands.

| Epoch | Date in UTC | CSIRO source | Role |
|---|---|---|---|
| A | 17 Feb 2022 | [53977](https://doi.org/10.25919/3wef-3851) | Reception |
| B | 10 Jul 2022 | [55632](https://doi.org/10.25919/w2v2-k704) | First check |
| C | 5 Feb 2023 | [58052](https://doi.org/10.25919/bf29-2a68) | First check |
| D | 8 May 2022 | [55350](https://doi.org/10.25919/k96e-kb32) | Replication |
| E | 15 Jun 2022 | [55436](https://doi.org/10.25919/mzj2-7s46) | Replication |
| F | 16 Dec 2022 | [57527](https://doi.org/10.25919/nh40-m154) | Replication |
| G | 13 Mar 2023 | [58440](https://doi.org/10.25919/cv59-ng21) | Replication |

The [design](protocol.md), [Parkes plan](parkes_plan.md) and [input manifest](parkes_lock.json) predate the first power reads. The [row-alternation lock](test_lock.json) followed A and preceded B and C. The [replication lock](replication_lock.json) includes the first results and the two reduction programs. These local hashes check file consistency. They are not independent timestamp certificates.

The [first](observations.csv) and [replication](new_observations.csv) manifests record permanent API URLs, header hashes, frequency-axis hashes and approximate velocity corrections. For each file we used bytes 0–46079 and a 120,000-byte slice of its first DAT_FREQ vector beginning at 37440 + 108 + 8 × 246000. Its channel grid is assumed constant over the file. The predicted received frequency varies by about 240 kHz across the observations. The channel spacing is 488.28125 Hz. The observatory's motion at mid-scan and an LSRK correction, both in the radio velocity convention to first order, place the template. The window spans 375 kHz around the prediction. No peak is fit to these data.

We checked 3,920 weight, scale and power ranges, 315,506,688 bytes in total, from the 229.58 GB of indexed files. The [A](A_ranges.csv), [B](B_ranges.csv), [C](C_ranges.csv) and [D–G](new_ranges.csv) manifests give inclusive bounds and SHA-256 values. The [PSRFITS](https://www.atnf.csiro.au/research/pulsar/psrfits_definition/Psrfits.html) files contain two autocorrelation and two cross-correlation products. We multiply each autocorrelation by its own DAT_SCL, remove each channel's phase mean and sum the two receptors. DAT_OFFS cancels algebraically. All retrieved weights were unity. Absolute unpulsed sky flux, absolute polarization calibration and the radio-frequency phase are unavailable from this extraction.

## Statistics and limitations

For each file the four consecutive phase bins with highest power away from the test window set the on gate. We subtract the complementary 124-bin mean. A half-rotation control subtracts the mean of the 120 bins outside both four-bin gates. A weak pulse tail could leak into the baseline. A linear frequency continuum comes from both sides at 8–20 km/s from the line. The line statistic uses an ordinary least-squares projection onto a Gaussian of fixed unit peak, 2 km/s FWHM, restricted to ±4 km/s. Each row's continuum is removed. The divisor is the file-mean continuum at each frequency. Equal weighting gives the same mean as fitting the averaged file spectrum. The ten displaced centres are ±8, 12, 16, 20 and 24 km/s relative to the prediction. The projections share continuum estimates and the nearest controls overlap their fitting ranges. Their scatter and the standard error of consecutive eight-row means provide operational checks, without a formal null probability. See [first controls](controls.csv), [new controls](new_controls.csv), [first files](scans.csv) and [replication files](new_scans.csv).

The phase-resolved estimate fits the four gate bins of the excess to the continuum profile and its negative centred finite difference. The derivative coefficient divided by assumed 0.05 gain is a conditional first-order displacement. It depends on pulse width, spectral structure, baseline leakage and the assumed gain. No causal impulse response can be inferred from this projection. The larger B+C estimate of 5.16 ms also depends heavily on file 2543784. For D–G the early and late halves give 2.53% and 4.86% excess. Scintillation, intrinsic pulse variability and ordinary interference can produce changes.

The [time metadata](timing.csv) verify 784 exposures of 9.977856 s. OFFS_SUB increments can differ by one spin between adjacent rows. PERIOD was unfilled, so the nominal phase-bin width uses the shared PSRPARAM spin frequency. The sign of the alternating broadband projection was fitted separately in each file. This biases its estimated magnitude high. The same signs were applied to the line and controls. Injections add fractional changes to each row's measured continuum and a matching 5% contribution to its Gaussian projection. Thresholds change when the fitted signs change. This tests the resulting statistic after folding and extraction. It does not simulate a propagating waveform, nonlinear amplification or a real clock. The 100% case is a stress test of a mean signal varying between zero and twice the mean.

## Reproduction

Use the [repository environment](../../requirements.txt). Run `python verify.py` offline to recompute the calibrated marker fits and all reported decisions from the two compact fold products, and to check manifests. In a working copy, these commands also reproduce the observations from public archive ranges, then verify every cached range and recompute the results without network access. The live catalogue can change. Direct API URLs redirect to temporary download links generated by CSIRO.

```sh
python paper.py
python parkes.py select
python parkes.py ABC
python measure.py
python replicate.py fetch
python replicate.py evaluate
python timing.py
python archive.py --fetch
python verify.py --raw --catalog
python plot.py
```

The timing audit makes small extra range requests. The scripts never request the full 16 GB FITS files. Full-file checksums have not been verified.
