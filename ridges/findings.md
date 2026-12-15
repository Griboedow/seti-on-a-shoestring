# A second radio line predicts MLc6 in four sky directions

**A common clock explains a promising-looking radio signal towards HIP 56802.** A much stronger line 61 MHz away predicts where MLc6 will appear. Multiplying that line's measured frequency and drift by **919/880** puts the strongest response at zero channel offset in all six scans. Three of these look at different stars about 29° away. This strongly favours radio interference. The result gives no evidence that the transmission came from HIP 56802.

![Strength in the comparison directions and forecasts of MLc6 from a different radio band](continuation.png)

## The 61 MHz test

[Ma et al. (2023)](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf) reported eight signals in observations of five stars. Their 2022 follow-up did not recover them. [Margot et al. (2023), §4.3 and Table 3](https://arxiv.org/pdf/2308.02712#page=9) subsequently identified interference in MLc3, 4, 5, 7 and 8. They noted the approximately 4 MHz spacing of MLc4 and MLc5 and discrepancies in published drift signs and times. They left MLc1, 2 and 6 outside their chosen drift range.

[Pardo et al. (2025), Table 2](https://arxiv.org/pdf/2505.03927#page=10) also flagged the star and frequency band of MLc6 among the highest-background 5% of combinations in their search. The question here is whether a particular signal elsewhere in the spectrum can predict the candidate itself.

We examined all eight [original candidate strips](https://github.com/PetchMa/ML_GBT_SETI/tree/5f9c006a2960683969d9face28119af4d5b410b5/data_archive). Each covers about 11.6 kHz in three alternating target and comparison visits. The clue for MLc6 came from frequencies far beyond those strips. The [2017 Green Bank hit table](https://seti.berkeley.edu/lband2017/downloads.html) contains several lines moving together near multiples of 12.5 MHz. A weaker family matches a nominal 1,435.9375 MHz candidate and a 1,375 MHz reference. Both are multiples of 1.5625 MHz, with indices 919 and 880.

We [fixed their ratio](https://github.com/Griboedow/seti-on-a-shoestring/blob/e5c4b9e/ridges/anchor_plan.md) after seeing the candidate spectra and catalogue hits, before retrieving the full-resolution reference band. We then read 16 integrations per scan from the [original files](anchor_inputs.csv) at 1,375.006 MHz. We fitted the reference alone, multiplying its frequency and slope by the fixed ratio without a free offset. The [candidate fits](tracks.csv) were already saved. No target-scan interpolation is needed for this test.

| Pointing | Predicted MLc6 at scan start (Hz) | Track rank in local band | Midpoint error on target (Hz) | Positive integrations |
|---|---:|---:|---:|---:|
| HIP 56802 | 1,435,943,415.57 | 1 / 4,068 | +0.124 | 16 / 16 |
| HIP 55875 | 1,435,943,499.47 | 1 / 4,068 | | 15 / 16 |
| HIP 56802 | 1,435,943,580.85 | 1 / 4,069 | −0.079 | 16 / 16 |
| HIP 55884 | 1,435,943,657.15 | 1 / 4,071 | | 13 / 16 |
| HIP 56802 | 1,435,943,729.02 | 1 / 4,072 | −0.056 | 16 / 16 |
| HIP 55937 | 1,435,943,796.63 | 1 / 4,072 | | 16 / 16 |

These are [fitted differences](anchor_test.csv) between two trajectories sampled with 2.836 Hz channels, with extra digits for reproduction. They do not measure absolute frequency to millihertz precision. Positive means above the robust row background when weighted along the prediction. All three comparison scans together give the highest score among 3,968 common channel shifts. Omitting any one of the three [preserves this rank](anchor_stack.csv). The shifts share pixels. These ranks cannot be multiplied together or interpreted as the chance of extraterrestrial origin.

## An independent reduction

A [separately written analysis](../offcheck/findings.md) used a quadratic forecast and a rank-based filter with symmetric side bands. The predicted track ranked first in the two combined comparison scans for MLc3 through MLc8. MLc1 and MLc2 were sensitive to choices of width and trajectory. The analyst also compared **every one of the 196,608 power values** in MLc6's three comparison strips with the original telescope files and found exact agreement. Both analyses use the same observations.

## How we found the clock

First we measured a line separately on each target visit, allowing for smearing over each 18-second sample. We interpolated the two intervening comparison tracks between neighbouring target centres, including the pointing gaps. We used the original timing from the archive and matched all 48 header rows with the [2017 observation log](crosscheck.csv). The signed windows in the [first attempt](first_pass.csv) often put the strongest signal at a search boundary. We [documented this](sign.md) before measuring power along any comparison track and repeated the fits with all drift signs reversed. The latter describe the target lines consistently. The first-pass [comparison results](validation_first.csv) remain available.

For each predicted track we subtract each row's median, divide by 1.4826 times its median absolute deviation and clip to [−4, 9]. We weight by a Gaussian with a base width of 0.85 channels plus the variance of uniform drift during one integration. We slide the prediction by every common integer frequency displacement that leaves the kernels inside the strips. We rank the summed score relative to those shifts. As a sensitivity check, a curved forecast also uses each target's local derivative.

| Signal | Target | Linear rank in two other pointings | Rank fraction × 16 | Curved rank |
|---|---|---:|---:|---:|
| MLc1 | HIP 13402 | 69 / 3,748 | 0.295 | 674 / 3,772 |
| MLc2 | HIP 118212 | 6 / 3,923 | 0.024 | 2 / 3,927 |
| MLc3 | HIP 62207 | 1 / 4,067 | 0.0039 | 1 / 4,067 |
| MLc4 | HIP 54677 | 1 / 4,040 | 0.0040 | 1 / 4,039 |
| MLc5 | HIP 54677 | 2 / 4,040 | 0.0079 | 2 / 4,039 |
| MLc6 | HIP 56802 | 2 / 4,016 | 0.0080 | 1 / 4,016 |
| MLc7 | HIP 13402 | 1 / 4,055 | 0.0039 | 1 / 4,054 |
| MLc8 | HIP 62207 | 1 / 4,036 | 0.0040 | 1 / 4,035 |

The [full results](validation.csv) use a factor of 16 for eight cases and both drift signs in the linear test. The curved results are diagnostics. The original ML selection used both target and comparison scans. The samples share background signals and some candidates share the very same scans. Consequently these are conditional frequency ranks, with no calibrated false-alarm probability for an entire archive. MLc1 and MLc2 have the greatest sensitivity to trajectory choice. A weak score alone does not locate a signal on a star.

To test sensitivity we added Gaussian lines separately at 128 translated positions per candidate. At peak increments of 0.25, 0.50 and 1.00 row noise scales, [195, 845 and 1,024](injections.csv) of 1,024 trials respectively exceeded the threshold set by a 16-fold rank correction at 0.05. These are exact-template injections against the original backgrounds. They omit frequency wander and the difficulty of locating the primary signal.

## Distant harmonics and limits

The [multiple-line analysis](clock_plan.md) excludes the central ±10 MHz and the 1.20–1.35 GHz attenuation band. It uses drifting hits with S/N ≥20, within 50 parts per million of integer multiples of 12.5 MHz. We group rows within 0.009 parts per million in fractional offset and 0.026 parts per billion per second in fractional drift around a seed, using only one row for each of at least three harmonic numbers. Medians give the frequency scale and drift. We retain the [different families](families.csv) and [both selection rules](remote.csv).

* In all target visits for MLc4, 5, 7 and 8 the largest family of 11–18 distant harmonics predicts the observed line within 4.7 Hz. In comparison directions that family is sometimes secondary or the translated score is weak.
* MLc6 requires choosing the closest family, with 3–4 harmonics on target. It is not the largest in any target visit. This multiple-harmonic estimate fails in all three other pointings, missing the frequency by about 8 kHz. A single stronger reference is visible in all six and gives the much more accurate prediction above.
* The nominal frequencies and family structure were discovered by trying several spacings. The ratio test uses a newly extracted part of the same observations. It tests a physical explanation of an existing pattern. It cannot identify a device or distinguish all possible routes through the receiver and its sidelobes.

## Can the same recipe predict four other candidates?

We [fixed the four frequency ratios](https://github.com/Griboedow/seti-on-a-shoestring/blob/13cd2ce/ridges/extension.md) before extracting 18 more [reference spectra](extension_inputs.csv). MLc4 and MLc5 share one sequence of reference observations. The first estimator capped the normalized reference intensity at 20, as in the MLc6 fit.

| Candidate | Ratio to reference | Three midpoint errors on target (Hz) | Ranks in the three other directions |
|---|---:|---|---|
| MLc4 | 1373 / 1375 | −2.53, −0.03, +0.18 | 2, 2, 46 |
| MLc5 | 1377 / 1375 | −2.27, −0.71, −0.08 | 1, 1, 1 |
| MLc7 | 119 / 110 | −16.42, +17.04, −6.06 | 2, 18, 3 |
| MLc8 | 138 / 110 | −0.97, −0.68, +1.44 | 2, 47, 2 |

The [fixed estimator](extension_test.csv) got nine of twelve target frequencies within a 2.836 Hz channel. All three MLc7 forecasts missed this tolerance. Its reference is exceptionally bright. In the three target scans the cap flattened about 24–25 neighbouring channels per integration, and the fitted slope hit its search boundary. The predicted track still ranked in the top 1% in ten of twelve comparison scans across the four candidates. Each comparison window offers about 4,070 translated tracks.

**Exploratory follow-up.** We removed the cap from the reference measurement. In a ±60 Hz neighbourhood of the catalogue track, each integration contributes an intensity centroid above three robust noise scales if one exists. A straight line through those centroids sets the reference. The [new estimator](bright.py) leaves the frequency ratios unchanged. With this choice the [largest midpoint error](bright.csv) is 0.84 Hz over all 15 target visits to MLc4–8. The prediction is the strongest response in 11 of the 15 other pointings and all 15 target visits. This is a useful diagnostic of shared clocks. The change was prompted by the failed MLc7 forecast and does not erase it.

## Reproduce

Run in this directory using the repository requirements. For the wide-band catalogue steps, first run `python prepare.py` inside [network](../network/) if the reduced hit list is absent. This downloads about 10.77 GB. The eight public strips require about 13 MB. Only ranges of the [Berkeley HDF5 products](https://seti.berkeley.edu/opendata/) are needed for the MLc6 reference, about 301 MB.

```sh
python read_archive.py
python tracks.py --first
python tracks.py
python tracks.py --first --predict
python tracks.py --predict
python catalogue.py
python remote_clock.py
python anchor_data.py
python anchor_test.py
python figure.py
python extension.py
python bright.py
python verify.py
```

The [source reader](read_archive.py) verifies the upstream file hash and extracts literal buffers without executing serialized objects. The [HDF5 range reader](../offcheck/remote_h5.py) checks the source host, requested byte ranges and data layout. The [Breakthrough Listen program](https://seti.berkeley.edu/ml_gbt/) provided the public observations. We use the candidate release by Ma et al. and the [Enriquez et al.](https://arxiv.org/abs/1709.03491) hit list, reduced and transformed here. The original observations and code remain subject to the source terms.
