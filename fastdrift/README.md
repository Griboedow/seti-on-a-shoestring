# Two fast-drifting radio signals toward nearby stars

**MLc2 is strongly consistent with clock-related interference.** A frequency grid measured in distant bands predicts the candidate in all six pointings. It also predicted a previously unexamined lower sideband in the original telescope data. The resulting triplet has the spacing and shared drift expected when an electronic carrier acquires modulation sidebands.

**MLc1 remains unlocalized.** The feature is about 100 Hz wide, much broader than the smear from integrating a drifting pure tone. Its change of drift is difficult to reconcile with one circular motion of a stable transmitter. We found neither a similarly strong replica within the surrounding 2.97 MHz nor a convincing continuation in two additional stellar pointings. These are limited negative tests. There is no positive evidence placing either emitter at another star.

## Context and scope

[Ma et al. (2023), Table 1 and Figure 14](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf#page=7) selected eight signals from a large Green Bank Telescope search. Their May 2022 follow-up did not recover them. The original ML scores concern a pattern in the input data and cannot be interpreted as probabilities of extraterrestrial origin. [Margot et al. (2023), Section 4.3 and Table 3](https://arxiv.org/pdf/2308.02712#page=9) explain the timestamp, band-center and drift sign discrepancies. Their search did not attempt these two fast candidates. [Painter et al. (2025)](https://arxiv.org/pdf/2412.05786#page=19) report that MLc1 was below their kurtosis threshold. [Pardo et al. (2025), Table 2](https://arxiv.org/abs/2505.03927) report that neither passed their initial cross-correlation filter.

We use the [released spectrograms](https://github.com/PetchMa/ML_GBT_SETI/tree/5f9c006a2960683969d9face28119af4d5b410b5/data_archive), the [GBT archive](https://seti.berkeley.edu/opendata/), and the [2017 public hit lists](https://seti.berkeley.edu/lband2017/downloads.html). Positive drift means increasing received frequency. The [scan headers](../ridges/headers.csv) put MLc1 at MJD 57541.689016 and MLc2 at 57752.909491. Table 1 gives the centers of the released snippets, so those numbers need not equal a line's frequency. Scans 0, 2 and 4 are the target visits, interleaved with 1, 3 and 5 toward different stars.

All checks are **retrospective**. The first-pass target fits and some 2017 hits were known when the [wider-band tests](protocol.md) were fixed. A [further test](extension.md) specified two other pointings before their power was accessed. These local design notes have no external timestamp. We distinguish predictions on unopened frequencies from fits to already selected data. Nearby translated tracks are correlated. No quoted score, rank or simulation count is a global false-alarm probability.

## MLc1 toward HIP 13402

![Measured widths, conditional narrow-signal injections and corrected drift](mlc1.png)

### The signal fills many frequency channels

A 17.986 s integration sweeps across 15–25 Hz at the measured drift rates. We fit a Gaussian convolved with that sweep separately in each visit. The fitted full width at half maximum (FWHM) describes the Gaussian **before** the integration sweep. It includes the receiver response and any unresolved frequency fluctuations. We have no voltages with which to distinguish modulation, instability, scattering or multiple blended components.

| Visit | Midpoint from scan 0 start (s) | Drift (Hz/s) | Sweep (Hz) | Fitted FWHM (Hz) | Largest FWHM from 256 narrow injections (Hz) |
|---|---:|---:|---:|---:|---:|
| 1 | 143.89 | −1.400 | 25.2 | 91.8 | 21.9 |
| 2 | 860.89 | −0.839 | 15.1 | 103.6 | 10.7 |
| 3 | 1567.89 | −1.090 | 19.6 | 93.4 | 31.1 |

The [per-integration scores](profiles_time.csv) are positive in 47 of 48 target rows. The strongest single row contributes at most 12% of the signed sum in any one visit. Simultaneous excess on both sides of the track, 35–75 Hz from its center, is present in 15, 13 and 7 of the 16 rows. The summed products of the two wing powers exceed all 256 translated controls in each of the first two visits. Eleven control positions do as well in the third. The [wing check](wings.csv) reduces the chance of mistaking between-row frequency wander for a broad feature within a row.

For each visit, insert a synthetic unresolved tone (Gaussian σ = 0.85 channel, plus the same sweep) into 256 other locations in the actual panel and refit with variable width. Match the observed profile score and approximate its row-dependent strength. A separate set injects the fitted broad shape at the same locations to measure noise sensitivity. The 2.5–97.5% recovered width ranges of the broad injections are 68.6–131.7, 89.0–125.6 and 57.5–132.7 Hz. Results depend on the assumed profile and the selected intensities. See [fits](profiles.csv), [injections](conditional_injections.csv) and [summary](motion.csv). The same fitting code gives much smaller widths of 7.7, 4.0 and 3.3 Hz for MLc2.

### A test of simple celestial motion

Subtracting the estimated observatory term f × aobs / c from the [scan metadata](../network/scans.csv) changes the three drift estimates to −1.318, −0.758 and −1.012 Hz/s. If entirely Doppler, the equivalent receding accelerations are +0.332, +0.191 and +0.255 m/s². A clock drifting intrinsically can mimic such accelerations.

For a stable transmitter with **one** circular Doppler component, the corrected drift r is sinusoidal. For period P greater than twice the endpoint separation (2,848 s), the endpoint samples are on an arc shorter than half a cycle. Negative endpoint drifts require a negative drift throughout that arc. Then r″ = −(2π/P)² r is positive and the middle point must lie on or **below** the endpoint chord. Instead the measured middle drift is **0.405 Hz/s above** it. The [conditional error range](curvature.csv) of that contrast from 256 broad-profile simulations is −0.132 to +0.142 Hz/s between the 2.5th and 97.5th percentiles.

This is a diagnostic of a restricted model. The chord argument is exact for instantaneous samples and equal, shift-invariant linear averaging. Our fitted finite-scan slopes can also be affected by changing shape or intensity. Shorter periods, eccentric or multiple motions, intrinsic frequency control and unstable oscillators evade the argument. There is no measured orbit or distance.

### Two checks outside the selected window

- **Copies.** Search an entire 1,048,576-channel native panel in each visit (1,185.933–1,188.906 MHz). Translate the fitted track including its changes in rate. Also reflect its frequency evolution about a fixed frequency and translate that. For each displacement use the minimum of the three visit scores. Outside ±12 kHz of the snippet center, the best same-sense score is 2.49 and the best reflected score is 2.18. The selected track's score is 6.74. With a wider kernel based on the later shape fit these become 2.59, 2.26 and 8.14. In the 2017 hit lists, only 11 entries from 8 scans fall within 12 kHz of the inferred starting frequency, none with |drift| above 0.3 Hz/s. The list also missed MLc1 itself. See [copy tests](copies.csv), [top peaks](copy_peaks.csv), [wider fit](copies_broad.csv) and [hit counts](occurrences.csv).
- **Other pointings.** The last preceding scan of HIP 11548 began 447 s before the cadence. The first following scan of HIP 21556 began 2,180 s after its start. Neither continuing the three-center line nor extrapolating the nearest visit's tangent gives an appreciable excess. Allowing ±900 Hz and −1.8 to −0.25 Hz/s, the best peaks rank 14/301 and 151/301 against equally searched, translated windows. Repeating with a 40 Hz Gaussian σ gives ranks 43/301 and 53/301. Neither direction supplies a secure identification. See the [original](extra_tests.csv) and [wider](extra_broad.csv) tests and [translated controls](extra_controls.csv). These are separate from the three interleaved directions in the released snippet.

## MLc2 toward HIP 118212

![The MLc2 triplet, the wider grid and the predicted signal in comparison directions](mlc2.png)

### How the prediction was made

A hit near 1,347,834,353 Hz in the second target visit has nearly the same drift as MLc2, around +0.421 Hz/s. A much stronger family lies near multiples of **33.1776 MHz**, a standard commercial oscillator frequency ([Microchip VT-802A, Table 1](https://ww1.microchip.com/downloads/aemDocuments/documents/TCG/ProductDocuments/DataSheets/VT-802A-Voltage-Controlled-Temperature-Compensated-Crystal-Oscillator-DS20006688.pdf#page=11)). The strong line near 1,360.276 MHz is harmonic 41. Multiplying its frequency by 325/328 predicts the weaker cataloged line. MLc2 is about 27,648 Hz above that line. This suggested a finer grid with step 33.1776 MHz / 1,200. **Those relationships were noticed after looking at the data.**

We then masked 1,340–1,370 MHz, including both clues. For each scan separately, gather nonstationary 2017 hits within 14 kHz of nominal harmonics, requiring |drift| > 0.04 Hz/s. Divide each frequency and drift by 1,200 times its harmonic number. Take the densest group within ±10 Hz when scaled to MLc2, allow one vote per harmonic, and use the median step and step derivative. In the six scans, [13–17 distant harmonics per scan](clock_witnesses.csv) predict steps from 27,647.8765 to 27,647.8939 Hz. Multiply by 48,751 to predict the candidate. There is no local frequency or phase fit in this forecast.

| Pointing | Distant harmonics | Predicted drift (Hz/s) | Target start error (Hz) | Rank of linear forecast |
|---|---:|---:|---:|---:|
| HIP 118212, visit 1 | 13 | +0.521 | −1.83 | 1/3,089 |
| HIP 117207 | 15 | +0.468 | — | 1/3,091 |
| HIP 118212, visit 2 | 16 | +0.419 | +0.30 | 1/3,091 |
| HIP 117286 | 13 | +0.400 | — | 4/3,091 |
| HIP 118212, visit 3 | 17 | +0.430 | −0.09 | 1/3,091 |
| HIP 117334 | 13 | +0.440 | — | 1/3,091 |

Each start error compares the first-pass target estimate with the prediction. All are smaller than one 2.794 Hz channel. Each rank compares the unshifted forecast with nearby integer translations in the same scan. [Linear and curved forecasts](forecast.csv) use the distant bands alone. The curved version interpolates their scan starts and rates with a cubic Hermite spline. The last scan lacks a later anchor.

### A test on new frequencies

Before accessing the wider telescope power we specified order **48,749**, opposite MLc2 about 48,750. The lower sideband is outside the authors' 11 kHz snippet. The central line was already known from one entry in the public hit list. The [51-order panel](sidebands.csv) tests fixed predictions in the original target data using the curved forecast.

| Predicted order | Interpretation | Visit 1 score | Visit 2 | Visit 3 |
|---|---|---:|---:|---:|
| 48,749 | Predicted lower sideband | 12.8 | 31.7 | 22.5 |
| 48,750 | Carrier | 32.0 | 74.9 | 60.0 |
| 48,751 | Published MLc2 | 10.1 | 34.6 | 23.5 |

The highest minimum score among the other 48 orders is 2.64. A separate [translation search](copy_peaks.csv) over 1,039,690 shifts finds the same two lines as the strongest copies besides MLc2. The next distinct peak has a weakest-visit score of 2.41. After the fixed test, locally fitting the three lines puts their sideband midpoint within **0.52 Hz** of the carrier in every visit. Their half separation differs from the predicted step by at most 0.26 Hz. See [triplet fits](triplet.csv), [symmetry](symmetry.csv) and [per-row strengths](row_strength.csv). The shared drift and symmetry are consistent with a modulated electronic carrier. Power data alone do not identify a particular modulation scheme or device.

A [wider census](clock_census.csv) finds at least five consistent nominal harmonics in 820 of 4,799 indexed scans across 77 sessions. This counts the clock family. The 2017 hit list contains only [one matching local entry](nearby_clock_hits.csv) in the narrow neighborhood when both frequency and drift are required to agree. Sensitivity there is limited. The shared clock across unrelated pointings and the successful lower-sideband prediction are strong reasons to classify MLc2 as interference. An analogous use of clock-related features in another case is described by [Sheikh et al. (2021)](https://www.nature.com/articles/s41550-021-01508-8).

## Reproduce

Run from this directory. The scripts use Python with NumPy, pandas, SciPy, Matplotlib, Requests, h5py and hdf5plugin. They rely on the repository's [safe byte-array reader](../ridges/read_archive.py), saved [first-pass tracks](../ridges/tracks.csv), [cross-index](../ridges/crosscheck.csv), [HDF5 range reader](../offcheck/remote_h5.py), [archive index](../offcheck/archive_index.csv) and the [2017 reduced hit data](../network/findings.md). Rebuild `network/reduced` following that study if absent. No pickle objects are executed.

```sh
python fetch.py
python external.py
python copies.py
python clock.py
python profiles.py
python injections.py
python motion.py
python beyond.py
python broad.py
python figures.py
```

The first two commands use validated HTTP 206 ranges, one compressed frequency chunk for each of 16 time integrations in each of eight stellar scans. The full range cache is about 406 MB. Existing range blocks from the archive check are reused when available. [Target panels](panels.csv) and [additional panels](external_panels.csv) include SHA-256 digests of the extracted ascending-frequency float32 arrays. `external.py --refresh` can rebuild the [two extra file references](external_index.csv) from the Berkeley index. Raw data and temporary files remain in ignored `scratch/`.

For the copy and clock scores, each row is locally centered and scaled using the median and median absolute deviation, then clipped before projection on a Gaussian track. The resulting summed scores are scaled relative to the median and median absolute deviation of their frequency translations. The copy tests compare the best common minimum against 2,000 independently rotated alignments of the second and third scan arrays. Profile-fit scores in `profiles.csv` use a separately normalized swept model. These scales differ from the original publication's S/N. The analyses reuse the same underlying telescope data, including the 2017 hits and archive cutouts.
