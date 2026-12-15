# Methods and reproducibility for the HIP 13402 analysis

See the [results](README.md) and [full-width comparison test](nearby.md).

## Why search this way?

[Ma et al. (2023), Table 1 and Figure 14](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf#page=7) selected a radio feature designated MLc1. The target star identifies the **pointing**. The telescope did not localize a transmitter to that star. The 2022 follow-up did not recover the signal. [Margot et al. (2023), section 4.3](https://arxiv.org/pdf/2308.02712#page=9) documented a frequency-axis sign issue and left this signal outside their drift search limits. Here, all rates use physically increasing topocentric frequency.

A broad electronic sideband can move with the difference of two clocks. A repeated instrumental image can instead preserve or reverse a complicated drift pattern across very different frequencies. A precedent for testing frequency families in technosignature data is [Sheikh et al. (2021)](https://www.nature.com/articles/s41550-021-01508-8). It motivates a test, without establishing this signal's cause.

The three visits on 2 June 2016 began 0, 717 and 1,424 seconds after MJD 57541.6890162037. The [measured profiles](../fastdrift/profiles.csv) are much broader than a monochromatic line smeared by one 17.986 s time integration. At each visit, use a different measured line center and drift. No orbit or interpolation across the gaps enters the remote-band forecasts.

| Target visit | Midpoint (MHz) | Drift (Hz/s) | Intrinsic fitted Gaussian sigma (Hz) |
|---|---:|---:|---:|
| 1 | 1188.537588 | −1.400 | 38.97 |
| 2 | 1188.536913 | −0.839 | 43.99 |
| 3 | 1188.536234 | −1.090 | 39.66 |

Here “intrinsic fitted” excludes the known sweep within each time bin but still includes the instrumental response and unresolved time variation. We used archived high-resolution **power spectra**. These do not preserve voltage phase. The clocks and phases discussed below refer to changes in the positions of features in the power spectrum.

## What was held back?

[The design](design.md), [anchor lines](anchors.csv) and [numerical predictions](predictions.csv) were recorded in commit `99dc3ee` before this analysis retrieved the new regions. A local search of the original 2.97 MHz region, the published candidate windows and the thresholded 2017 hits were already known. The remote data are additional frequencies from the same three observations. No fresh observation or independently selected sky position is implied.

* We made 41 fixed predictions. Three clock proxies A, B and C came from conspicuous narrow signals in the 2017 hit list. Their nominal fundamental is close to 10.23 MHz. Four translations per clock and another four for a static tick test repeated sidebands. Fifteen forecasts test the reflected frequency 2G − F around possible moving carriers G. A six-track instrumental family tests receiver translations and a reflection. Four small integer ratios test frequency multiplication or division. The fixed hypotheses overlap. All 41 count toward the adjustment.
* Three more models allow an unknown offset anywhere in the new blocks. They preserve, reverse or proportionally scale the entire pattern of observed displacements. In each block and model we selected 50 positions on visits 1 and 2, using the weaker of their two matched scores. Commit `9defbad` recorded the [shortlist](training.csv) and its [digest](training.sha256) before requesting the third-visit bands. The validation cannot refine those positions.
* All three visits use the forecasted centers, rates and Gaussian widths, with the rms sweep added in quadrature. The signed frequency filter subtracts two half-weight copies at six widths. We standardize input locally, cap extreme pixels and standardize the summed score relative to translations in each block. That score does not have a calibrated normal distribution.
* For a fixed prediction, compare the three-visit minimum with that at all valid common shifts up to 500 kHz in either direction and multiply the upper-tail fraction by 41. For a free location, use 9,999 circular displacements of the third visit. Each displacement is common to the three transformations in one block. Compare with the **maximum** over all 2,550 shortlisted locations in each realization. The frozen gates require an adjusted fraction ≤0.025 in the respective family, minimum score ≥3, and at least 10 positive rows in **each** visit.

The controls assume approximate translation exchangeability. Coarse-channel edges, persistent interference and local noise changes violate it to some degree. A rank describes this conditional comparison. It is not a probability that the source is local or extraterrestrial, and it does not correct for the original selection of MLc1.

## Checking alternatives after the frozen search

* [robust.py](robust.py) repeats the free-family control using displacements between 500 Hz and 10, 50 or 150 kHz. At a block edge use the same distance inward. This preserves more local spectral structure than the primary circular shift.
* [clock_check.py](clock_check.py) stacks the untruncated powers of the five clock controls at their predicted rates, interpolating to 1 Hz offsets around the forecast center. The true native resolution remains 2.836 Hz. The separate local fit uses the same diagnostic as below.
* [kinematics.py](kinematics.py) inspects the training and three-visit leaders of each block, along with MLc1 itself. Use the same signed Gaussian profile and freeze the sweep correction. Measure the strongest rate from −2.5 through +2.5 Hz/s in 0.01 Hz/s steps at the forecast midpoint, then allow an additional ±35 native bins around that midpoint. The grid steps do not measure parameter precision. A strong response when crossing a much brighter, slower feature can imitate a partial match. The local optimizations never change the locked scores.
* The [nearby comparison](nearby.md) repeats this local rate diagnostic at the midpoint and slope of the chord through the adjacent target visits. Its own primary filter uses row ranks rather than the clipped input of the remote search.

## Evidence already present in the 2017 catalogue

The [Enriquez et al. data release](https://seti.berkeley.edu/lband2017/downloads.html) includes a list of threshold crossings before event selection. It contains 10,426, 8,763 and 8,667 hits in the three target visits. The MLc1 line itself is missing from this list, as the [previous nearest-hit test](../ridges/nearby.csv) shows. The original catalogue limits the strength, bandwidth and drift of the signals that it can probe.

In [catalog.py](catalog.py) we used hits with absolute rates above 0.04 Hz/s and fitted an unknown signed factor and offset between an MLc1-like frequency sequence and a potential counterpart. The endpoint positions fix the factor. Every rate must fit within 0.25 Hz/s, the middle center to 70 Hz and all rates must share a sign. Among [63 loose coincidences](catalog_triples.csv) with absolute scale factors between 0.06 and 2, the largest factor was only 0.5635. The 15 above 0.4 cluster near familiar radio frequencies. Their measured drifts lack MLc1's strong change. The code also checks that five synthetic catalogue tracks are recovered. This checks the search code, not the completeness of the underlying catalogue.

A second exploratory test checked [134 low-order combinations](catalog_mixtures.csv) of two observed frequencies, (a L + b M)/n. We used positive a and n up to 5, nonzero signed b of magnitude at most a, and primitive triples of coefficients. Both constituent lines had to reappear within 3 kHz of their first positions. No combination fit all three MLc1 positions to 150 Hz and all three rates to 0.3 Hz/s. Unlogged, out-of-band and intermittent carriers can evade both tests.

## Clock-background diagnostic

The nominal GPS L5 carrier is 115 × 10.23 MHz in the [official GPS specification, section 3.3.1.1](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf#page=22). A 1 ms primary code sequence in [section 3.2.1.1](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf#page=18) motivates checking for 1 kHz periodicity. The nominal GPS [L1 and L2 frequencies](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf#page=119) are 1575.42 and 1227.60 MHz. [Galileo E5](https://www.gsc-europa.eu/sites/default/files/sites/all/files/Galileo-HAS-SDD_v1.0.pdf#page=22) also has components near relevant frequencies. These facts give context to the 10.23 MHz families. Frequency proximity alone cannot identify a transmitter. No navigation satellite is identified here.

The clock analysis was **retrospective**. Several spacings were explored before focusing on 1 kHz. In the original block, [comb.py](comb.py) masks a radius of 12 kHz around the candidate window center and 1 kHz around every local 2017 hit. It then measures the first ten Fourier harmonics of a 1 kHz repetition in each integration, separately in the lower and upper halves. For each trial speed between −2 and +2 Hz/s, rotate the coefficient of harmonic h by 2π h v t / 1000, sum over time and add the squared magnitudes over harmonics. The clock speed maximizing that statistic can be compared with the narrow-line rates without assuming any one line is the carrier.

A transfer check picks the rate in the lower half and evaluates the upper half at that rate on a common 0.02 Hz/s grid. There are 256 neighboring control spacings with fundamentals on the discrete Fourier grid, 3 to 130 frequency indices from the 1 kHz reference in both directions. The original band and remote blocks have different backgrounds. Neither the neighboring-period ranks nor the percent of peak power transferred correct for selecting 1 kHz after inspecting earlier data.

A more aggressive check projects out a stationary component and the three moving clock proxies independently for each harmonic. This removes most of the response to a broad MLc1-like periodic signal too. In the upper half of the original block, only about 11.5%, 0.23% and 3.1% of the idealized template power survive in the three visits. A weak residual cannot rule out a second weak comb.

## What the injection test measures

[Injection tests](injections.py) reuse real backgrounds at 16 positions per forecast or block-model pair. The injected fractional peak is the measured median for that ON visit, scaled by the stated factor. This is roughly 9.76%, 11.80% and 4.91% of the local power baseline at full strength. Each visit uses its own measured width and sweep. The tests assume a constant height within each scan. They add Gaussians to the raw 4,096-bin normalization segment and repeat the nonlinear standardization before filtering. The unmodified remote backgrounds set the whole-block scale and the null distribution.

For the free search the simulated first two visits must select a local maximum to within one preassigned width, above the 50th training peak for that block and mapping. The third visit is evaluated at that training maximum. The simulation does not rerun the entire competition across millions of bins for every injection. It conditions on the observed selection threshold, so the recovery rates are diagnostics rather than completeness limits for a different signal population. Injection strengths are **power contrasts**, not calibrated fluxes.

## Amplitude correlations

This exploratory test asks whether the changing brightness of the wide MLc1 feature in 16 individual integrations is shared by any persistent narrow carrier. We matched [637 catalogue triples](modulation_tracks.csv) with reported signal-to-noise ratios of at least 20 in each visit. A pair must be reciprocally nearest in frequency and rate after trapezoidal drift propagation. The frequency and velocity tolerances are 50 Hz and 0.15 Hz/s. Distances use scales of 20 Hz and 0.06 Hz/s. For each matched pair this metric uses the mean of the two rates times the elapsed time. The catalogue centers must stay at least 500 Hz from block edges. Only 22 triples have an absolute rate above 0.04 Hz/s in any visit.

For each triple, [modulation.py](modulation.py) extracts signed peak contrasts with a 5 Hz intrinsic sigma plus sweep. Apply an inverse hyperbolic sine at scale 0.05 to limit leverage from exceptionally strong lines. Compute correlations with MLc1 row contrast separately in each visit, with and without linear detrending. For a common displacement of the target relative to all carriers within each visit, take the largest absolute three-visit mean correlation. The control grid enumerates all 16³ cyclic shifts including the observation. This is a conditional stress test for synchronous power fluctuations. Cyclic stationarity is approximate, and multiple receiver artifacts can reflect the same process.

Importantly, the [target's own odd/even channel split](modulation_split.csv) gives a mean correlation of only 0.236 across visits, or 0.203 after detrending. Its brightness changes are poorly resolved. Even perfectly related weak copies need not show recoverable row-to-row synchrony.

## Additional controls on the observed interference

The free search is especially vulnerable to a few blocks with strong repeating signals. The primary common maximum deliberately includes these. After seeing that the 1227 MHz block dominated this maximum, we also computed one maximum for each block using the same rotations of visit 3. [strata.py](strata.py) multiplies the tail fractions by 17 and checks that taking the maximum over its 17 simulated series exactly reproduces the original [control distribution](null_maxima.csv). The [separate sensitivity check](block_sensitivity.csv) uses the same injection procedure with a fresh seed. This analysis was added after looking at the results. It cannot provide an independent claim of detection.

We used three other diagnostics to distinguish response to background structure from a matching drift.

* The [remote comb tables](comb_remote_power.csv) use the same mask as the primary-region clock diagnostic. A minimum coverage check retains only half-blocks with at least one third of the original channels after masking catalogue hits. In block 251 the first two lower halves have 26.9% and 31.9% left. Those two measurements and the corresponding [transfers](comb_remote_transfer.csv) are missing. This affects the exploratory comb analysis only. All 17 full blocks entered the primary tests.
* [texture.py](texture.py) compares independent integrations with equal time indices across ON visits. Split the ascending-frequency block in half, mask catalogue hits and MLc1, blank a 1,600-bin margin at both edges and use the difference of 8 Hz and 200 Hz Gaussian smoothings. For each of 16 time rows, cross-correlate the filtered power by Fourier multiplication and normalize by the product of the two vector norms. Average the correlations with equal weights. Report both the best common displacement within ±820 channels (±2.33 kHz) and correlations at specific row-dependent displacements. The latter use changes in center and rate, including the clock proxies' fractional changes scaled to the half-block midpoint. Masked samples are zero before smoothing. The fixed normalization does not compensate for changing mask overlap. These measurements describe fine spectral structure in the background. They cannot identify an emitter.
* [leakage.py](leakage.py) tests a simple broadband copy between receiver nodes in the exact overlapping channel ranges of the acquired blocks. A 187.5 MHz shift is exactly 66,125,824 native bins in this observation. Exclude the target and catalogued lines, difference adjacent channels and subtract the temporal mean per difference. These steps reduce slowly varying backgrounds and persistent narrow features. Compare the normalized correlation at the exact alignment with 506 offsets 4–256 bins away on either side. As an analytic scale check, adding a source component of relative rms 0.01 to a normalized destination with initial correlation r would produce (r + 0.01)/sqrt(1.0001 + 0.02 r). This measures the ability to see copied **power fluctuations**. It is not a calibrated limit on coupling between arbitrary voltages, receiver paths or isolated lines.

The total of successfully retrieved new spectrum and metadata ranges was 2,685,880,899 bytes. Charging retries at their full requested size brings the ledger to 2,692,187,889 bytes. The local OFF check also reused two time rows from the earlier archive audit. The older ON and hit-list caches are separate from that ledger. An empty cache, provider changes and retries can alter the totals.

## Data provenance and regeneration

The observations are public [Breakthrough Listen Green Bank products](https://seti.berkeley.edu/opendata/). The [archive index](../offcheck/archive_index.csv) records the source URLs and archive metadata, and the [pointing log](../offcheck/coordinates.csv) gives directions from the 2017 log. That log avoids a known issue with negative declinations in these HDF5 headers. The archive index times sometimes differ by one second from the actual file headers. Use the latter. See [Lebofsky et al. (2019), Table 3 and section 4](https://seti.berkeley.edu/listen2019/BLdata2019.pdf#page=11) for the instrumental channelization. One 1,048,576-bin storage chunk spans about 2.973 MHz here. The physical coarse channel is 2.9296875 MHz and the compute node bandwidth is 187.5 MHz. These are different quantities.

The tables in this directory are derived measurements. The original multi-gigabyte products stay with their providers. The 2017 hit catalogue was released by Breakthrough Listen under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The reduction rounds frequency to hertz, preserves row numbers, and stores the rates and signal-to-noise ratios at single precision. The [cross-check of the strongest fixed translation](leakage.csv) uses the matched power fractions after row-median normalization. Each spectrum digest covers ascending-frequency, little-endian float32 samples in row-major order.

Run in this directory with the [repository requirements](../requirements.txt). For a fast, offline audit of the published tables, run `python verify.py`. The analysis steps below are for reproducing the underlying measurements. Byte-range retrieval is single-threaded, validates the requested ranges and resumes from a local cache.

```sh
# Only chunk 46 of the 2017 hit list is needed (about 64 MiB).
cd ../network
python -c "import prepare; prepare.download(46,47)"
cd ../trace
python predict.py
python catalog.py
python local.py
python modulation.py select
python matched.py

# The retrieval steps share a 3 GB requested-byte ceiling, including retries.
python retrieve.py train
python search.py train
python comparison.py fetch
python comparison.py test
python retrieve.py validate
python search.py validate
python robust.py
python strata.py
python clock_check.py
python injections.py

# Restore only the old MLc1 ON blocks if not already cached (about 150 MB).
cd ../fastdrift
python -c "import fetch; [fetch.panel(r,download=True) for r in fetch.metadata() if r['candidate']=='mlc1']"
cd ../trace
python modulation.py test
python kinematics.py
python leakage.py
python texture.py
python comb.py local
python comb.py remote
python figures.py
python verify.py
```

[Local comparison code](local.py) uses the [pinned Ma et al. data archive](https://github.com/PetchMa/ML_GBT_SETI/tree/5f9c006a2960683969d9face28119af4d5b410b5/data_archive). The checked reader decodes literal arrays and never executes pickle objects. The [range reader](../offcheck/remote_h5.py) accepts only exact HTTP 206 responses from the specified Berkeley host. Download stages should run in sequence because they share one range ledger. All large working arrays are cached under ignored scratch directories.

The [training-band manifest](panels_train.csv), [held-out manifest](panels_validate.csv) and [comparison-band manifest](panels_off.csv) give identifiers and digests for verification. The published shortlist already exists on a fresh checkout. The training command compares regenerated positions with that file rather than replacing it. The SHA-256 of the shortlist is computed with LF line endings.
