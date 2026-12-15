# Phase curvature in a polarized OH feature

## Why this differs from the earlier W3 measurements

The [earlier two-line receiver](../polarization_angle/README.md) measured the cosine of an angle between Stokes directions at 1665 and 1667 MHz. It tolerated a unitary transformation common to those transitions. This test takes the relative phase of two **linear feed voltages** within a single transition. It can remove a different nuisance, a time-dependent diagonal response with arbitrary amplitudes and a relative phase offset plus slope in frequency. We look for a continuous change of the central slice relative to its immediate neighbors. Leakage and arbitrary changes of feed basis remain problems.

Let c be the mean of X times conjugate Y in a narrow spectral bin during one integration. Let φ be its argument. Three equally spaced bins give

```text
d = φ(lower) + φ(upper) − 2 φ(center).
```

An added phase α + βf contributes zero to d. In particular a common relative [feed delay](https://www.cv.nrao.edu/~bcotton/ObitDoc/RLDly.pdf) supplies such a slope. Static spectral structure is removed using a separate acquisition interval. The code combines the normalized complex products without unwrapping the component phases. For Y → Y exp(iθ) at the middle bin, the measured c there acquires −θ and d changes by +2θ. Half the change in d supplies θ modulo 180°. Each frequency uses both feeds at once. There is no requirement that the maser electric fields at different frequencies have a predictable absolute phase.

The measurement is a differential phase shift between recorded linear components, also called retardance. For a fixed X,Y basis such a shift can mix Stokes U and V while preserving I and Q. Interpreting it as a sky position-angle change would require a different model. A source controller would need to act selectively in a suitable polarization basis on the spectral region reaching the receiver. The [observational context](intake.md) includes the very narrow, multiple and sometimes overlapping components mapped with much finer angular resolution by [Fish et al.](https://arxiv.org/abs/astro-ph/0604531). These single-dish spectra cannot identify an individually controlled spot.

## Data reuse, calibration and timing

We reprocessed the [six 2016 GBT records](../polarization_angle/files.csv) already used for Stokes-angle measurements. There were no additional downloads or observing intervals. Sequence numbers 1, 6 and 12 in the W3 scan and the corresponding HIP9480 pointing provide 64 consecutive blocks each. The 768 previously checked ranges contain 200,835,072 bytes including the headers. The [decoder](../maser_targets/source.py) and [new extraction](capture.py) verify the two-bit format, packet indices, frequency, zero recorded dropouts and all local range digests. The original endpoints are HTTP and full remote files were not checked. HIP9480 was recorded 355 s later, 9.36° from W3. It tests signals that persist at the same instrumental frequencies.

- Each 11.2855 s stretch contains 4,036 nonoverlapping transforms of length 8,192 in one coarse channel, giving 357.628 Hz spacing. Combining four transforms gives 1,009 integrations of 11.1848 ms. The two later stretches start 112.855 and 248.280 s after the first. All advances follow packet counts, with no tracking on the later samples.
- The [acquisition spectrum](pilot.csv) identifies a strongly polarized region about 6.6 kHz below baseband bin 4014, the neighborhood selected by an [earlier total-power search](../maser_targets/forecast.json). The central bins 3994–3997 cover 1.431 kHz. Each has two references exactly four bins away. Sets 1 and 2 have centers {3994,3996} and {3995,3997} respectively. The 12 bins are distinct. A translated control shifts all bins down by 45.776 kHz. Frequencies here refer to signed baseband, and the central region is defined spectrally.
- We selected the frequency range on the full A mean spectrum. The first 96 integrations of A give the static phase in each triple. Each receiver uses the remaining data to choose one of 16 origins at a single 178.957 ms symbol duration. We [froze the two choices](forecast.json) and the [primary hashes](lock.json) before measuring the phase statistic on the other records. The record is local and has no independent timestamp. The original broadband studies had already used these events.
- The **long receiver** estimates the three phases after collecting all 64 transforms of each symbol. The **short receiver** computes a unit complex phase difference per four transforms, then averages those differences over the same symbol. The two orders of operations have different tolerance to fast variations. The interleaved sets use disjoint bins, but spectral leakage, shared source fluctuations, the digitizer and receiver can couple them.

The [power and coherence checks](geometry.csv) all passed on W3. Mean central coherence |⟨XY*⟩| / √(⟨|X|²⟩⟨|Y|²⟩) was 0.817–0.823, compared with at most 0.015 for the corresponding HIP9480 means. Every reference bin on W3 exceeded 0.45. Central power was 5.67–5.82 times that in the translated window. These values depend on the recorded bandpass and antenna basis.

## Analog forecast

The [protocol](protocol.md) specifies x′ = 1 − 2x² with θ = 45° x. A measured angle in one set predicts the sign in the other set one cell ahead by whether its magnitude is below 31.82°. Applying the same map twice predicts the second next sign. As in the [earlier derivation](../phase_magnitude/protocol.md), the signs alone can look like fair independent bits. The distinguishing information in this test is the relation to the preceding analog magnitude. We require both horizons, both sets and the same timing across stretches. The phase trajectory itself is allowed to lose memory across the gaps.

| Receiver | Stretch | Cells | Same sign | Median absolute θ | One-step accuracy | Two-step accuracy |
|---|---|---:|---:|---:|---:|---:|
| Long | A | 56 | 34 | 3.28° | 27.3% | 72.2% |
| Long | B | 62 | 30 | 3.51° | 41.8% | 59.2% |
| Long | C | 63 | 29 | 3.03° | 31.5% | 68.9% |
| Short | A | 56 | 32 | 3.19° | 30.9% | 68.5% |
| Short | B | 62 | 33 | 4.11° | 46.7% | 53.3% |
| Short | C | 62 | 33 | 4.94° | 36.1% | 65.8% |

All [one-step forecasts](directions.csv) chose the positive sign. Every two-step forecast except one chose the negative sign. Consequently the apparently high two-step accuracies mostly reproduce the observed sign fractions. No measurement passed the [balance, sign and prediction requirements](scores.csv). This result concerns a single angular scale, time grid and law. Weak changes and a different time scale remain possible.

## Replays and loss of sensitivity

The [replay design](replay.md) was written after the sky scores. All 64 placements in each arm reuse the same data. The 16 possible origins occur four times each. The examples include the real foreground, noise and unresolved components. We do not model a modulator at the emitter, switching through the Fourier window, propagation or fresh quantization. The common calibration interval in A is unaltered. The central 45° change is imposed on the entire measured cross product unless the table specifies a mixture.

| Intervention | Long, exact origin and all tests | Short, exact origin and all tests |
|---|---:|---:|
| Full analog map | 64/64 | 63/64 |
| 80% of aligned cross product | 27/64 | 24/64 |
| 50% of aligned cross product | 0/64 | 0/64 |
| Independent angles of the same marginal | 0/64 | 0/64 |
| One-step stochastic mimic | 0/64 | 0/64 |
| Binary signs of the map | 0/64 | 0/64 |
| Alternating timer or smooth sinusoid | 0/64 each | 0/64 each |
| Modeled leakage or common rotation | 0/64 each | 0/64 each |
| Rapid common response, known line, added map | 0/64 | 63/64 |
| Same central map in the electronics | 64/64 | 63/64 |

[Trial records](trials.csv) distinguish a pass from finding the correct origin. For example, on the full map the short receiver accepted all 64 but misplaced one origin. Across all B and C placements, sign errors were 159/7,952 for the long receiver and 232/7,952 for the short one. These are simulated state signs at the receiver cell midpoints. No message was extracted from the data.

For the half-strength mixture the cross-product multiplier is (1 + exp(−iθ))/2. In the tested angular range this exactly halves the phase excursion. Both methods recovered all 64 clock origins and still missed the fixed-scale rule in every case. The participating fraction is an assumed share of an aligned polarized cross product. It cannot be inferred as a fraction of maser spots or total intensity. An alternating timer has only 16 distinct origins in this benchmark. Repetitions are not independent estimates of a detection probability.

The rapid stress applies a new uniform common phase, a frequency slope up to 0.01 radians per Fourier bin and a gain from 0.7 to 1.3 every 11.18 ms. The short statistic cancels this perturbation on each integration. Under that stress its results matched the unperturbed map trial by trial. The long receiver combines data in different bases before cancellation and lost the signal. **This conditional advantage requires independent line identification.** The [post-replay eligibility check](eligibility.csv) recomputes the original long-time coherence with the imposed gains. Every ordinary map and mixture passed that cut. Every rapid-stress example failed it. An implementation relying on that same acquisition cut would lose the rapid-stress samples before either phase test.

An instrumental phase curve confined to the central bins is mathematically identical to the simulated source operation. The instrument row is an equivalence check using the same operation. Rapid common changes between individual Fourier samples, frequency-dependent mixing, and curved spectral phase are outside the cancellation guarantee. The negative control examples cover specific alternatives only. The method cannot discriminate a natural map, a deliberately steered map and an electronics artifact implementing that relationship.

## Verification and replay

Run `python verify.py` here with NumPy, SciPy and Requests. The offline check verifies the acquisition hashes, range offsets, phase and gain identities on stored dual-linear examples, forecasts by a separate direct phase calculation, the decision and coherence tables, and 78 sample receiver runs. Add `--all-trials` to rerun all 1,664 receiver cases. Add `--raw` to verify and reprocess every original cached byte range.

Each compact NPZ contains the measured cross products per four-transform integration, mean powers by frequency and receptor, the short Y power needed for leakage and gain checks, and 64 examples of the two complex Fourier amplitudes per bin. No raw GUPPI payloads are included. For a full rebuild use the commands below from this directory. The retrieval mode checks the existing sibling cache first and otherwise requests the original ranges into local ignored scratch. Without `--fetch` the measurement stays offline. The figure additionally requires Matplotlib. The original environment used Python 3.14, NumPy 2.4, SciPy 1.18 and `OPENBLAS_NUM_THREADS=1`. Different Fourier libraries can change floating-point roundoff and binary digests.

```sh
python study.py train --fetch
python study.py validate --fetch
python replay.py
python eligibility.py
python figure.py
python verify.py --raw --all-trials
```
