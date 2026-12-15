# Two-band polarization transfer in FRB 121102

## What could be detected?

For a linearly polarized field with arbitrary complex waveform s and angle θ, the two feed amplitudes are s (cos θ, sin θ). Rotation by 90° maps them to s (−sin θ, cos θ). This preserves source Stokes I point by point. In instrument coordinates, Q, U and V reverse together for any pair of orthogonal pure states. Common electric-field phase cancels. Estimating the polarization coherency provides the reference even when s changes unpredictably. The two bands can have completely different waveforms.

The hypothetical controller would have to act on a substantial fraction of the polarized emission reaching us, across both bands, fast enough to change it during one pulse. An ideal unitary switch conserves the intercepted power. That statement says little about the energy or geometry required to control the path of a distant transient. A wholly unpolarized isotropic field carries no such state signature under a unitary rotation. This search tests a modulation compatible with chaotic, stochastic or conventional carriers. It does not diagnose deterministic chaos.

[Published polarimetry](https://arxiv.org/abs/2307.02303) already finds high linear polarization and small-scale angle variability. The extra prediction here was exact **within-burst timing transfer** of a fitted binary sequence to a separate frequency band, together with a duration that repeats across bursts. The [data plan](acquisition.md) covers the literature and related repository work. The [protocol](protocol.md) fixes the receiver. The [lock](lock.json) binds the plans, primary code, range lists, training data and forecast before reducing the four additional bursts for polarization. This local record has no external timestamp. Published polarimetry and intensity-only localization were already available.

## Data and reduction

The [Green Bank release](https://seti.berkeley.edu/frb121102/technical.html) covers 26 August 2017, MJD 57991. Burst labels follow [Gajjar et al.](https://arxiv.org/abs/1804.04101), with [Zhang catalogue](https://seti.berkeley.edu/frb-machine/technical.html) IDs 1, 11, 37, 43 and 56. The third label is 11O, letter O. Two telescope scans and three recording nodes contribute. The single epoch and prior knowledge of bright polarized components limit generalization.

- [Files](files.csv) and [raw ranges](ranges.csv) identify 458 HTTP byte ranges totaling 146,860,544 bytes. Earlier [echo slices](../repeat_frb/README.md) overlap 5,256,192 bytes on 11A. The four fresh events contribute 117,487,104 bytes. The [archive ranges](archive_ranges.csv) add 25 requests and 48,506,880 bytes of differently processed data on the same events. Full files stay remote. The endpoints used plain HTTP. Content ranges, lengths, GUPPI packet counters and header fields are checked. Local SHA-256 digests support reproducibility without authenticating the remote files.
- Each pulse contributes 44.739 ms of dual-linear complex voltages in each of 56 channels of one 187.5 MHz node. Sample spacing is 341.33 ns. The predictor uses catalogue times with an empirical offset and slope from earlier intensity timing. All five peaks were within 9.16 ms of the estimates. There was no recorded clipping in these slices under the conservative test in [reduction.py](reduction.py).
- We used the [structure-based dispersion measure](https://doi.org/10.3847/2041-8213/ab13ae) 560.57 pc cm⁻³ from an earlier epoch. [Snelders et al.](https://arxiv.org/abs/2307.02303) report 560.105 for a different burst of this observing session. Substituting it changes the relative arrival times of our band centers by 0.49–0.75 µs, smaller than one 5.46 µs frame. The simulated 10.92 µs misalignment below is a stronger stress case. Intrinsic frequency evolution is still possible.
- A 524.288 µs excerpt around the strongest component is analyzed, totaling 2.097 ms on the four reserved pulses before power and exposure cuts. Two disjoint 41.016 MHz bands per burst are chosen from four by total power alone. In all cases a 5.859 MHz gap separates the selected bands. They share source physics, some signal processing, and potentially interference. Band B supplies a separate measurement of the A sequence within that selected window.
- We whiten per-channel noise with the 48 off-pulse windows also used to assess off-pulse statistics. Covariance eigenvalue ratios reached 1.74. The procedure cannot fully calibrate source polarization or time-dependent leakage. The same-channel inner products tolerate arbitrary static orthogonal changes of the Stokes basis. Raw `V = 2 Im(X Y*)` gives +2 for X = 1, Y = −i, with the [convention and caveats](protocol.md) given in the decision record. No absolute polarization angle or circular handedness is used.

## Locked measurements

The [profiles](profiles.csv) give the contrast in total I against off-pulse windows. The [scores](scores.csv) use the A signs, boundaries and weights unchanged on B. Positive Z means opposing state sums, with no Gaussian significance assigned. A is fitted and can produce large positive scores from tiny low-weight edge segments. The smaller state's share is measured in squared A weights. This quantity is distinct from its share of total emitted energy.

| Burst | Centers A / B (MHz) | I contrast A / B | Effective cells | Smaller share | Z on A | Z on B |
|---|---:|---:|---:|---:|---:|---:|
| 11A, anchor | 7041 / 6994 | 57.1 / 18.0 | 6.05 | 0.272% | 13.77 | −6.32 |
| 11C | 7041 / 6994 | 26.6 / 6.2 | 8.56 | 0 | 0 | 0 |
| 11O | 6244 / 6197 | 20.2 / 15.4 | 6.61 | 0 | 0 | 0 |
| 11Q | 6244 / 6197 | 25.7 / 27.5 | 4.37 | 0.173% | 8.45 | −8.07 |
| 12B | 7181 / 7134 | 26.0 / 28.3 | 5.56 | 0.065% | 8.49 | −8.98 |

Every unconstrained fit chose eight frames. With constant signs the merit reduces to a penalty per symbol, so the longest duration wins by construction. The duration agreement supplies little information in this regime. There were zero sign changes between sufficiently weighted cells in every pulse. The threshold was three. 11C failed the B power cut. All other pulses failed the eight-effective-cell requirement and the two-state balance criterion. Zero pulses passed, where the rule required 11A plus two fresh passes.

[Exploratory diagnostics](diagnostics.csv) inspect the shorter durations without changing that decision. At three and four frames the four adequately powered events all have at least eight effective cells. Across all four trial widths their smaller state accounts for less than 1.29% of squared A weights and Z on B is always ≤ 0. Even a free sign per frame along the fitted A principal axis gives at most 2.58% and a negative B score on each. Fine angle changes, faint components, infrequent switches, different alphabets, rotations between nonorthogonal states and other timescales can escape.

## Clock-independent intensity check

As a follow-up we read the [calibrated PSRFITS](calibrated.py) products. The archive uses its own dedispersion. Residual shifts to the adopted dispersion measure are rounded to the closest 10.24–10.32 µs sample. We choose a roughly 0.52 ms window anew by summed I and remove a distant baseline. Each window has 448 usable 183.1 kHz channels over the same two bands. We sum Q + iU over time and frequency after multiplication by exp(−2i RM λ²), following [Snelders et al., equations 11–15](https://arxiv.org/pdf/2307.02303) with their observed +93,586 rad m⁻². This tests the archive's Q/U convention. It does not independently calibrate the raw V sign.

Among the four adequately powered windows the [integrated linear fraction](archive_check.csv) is 0.883–0.995. Reversing the correction gives 0.050–0.212. The weak 11C estimate is 1.068, possible from baseline noise, positive magnitude bias and an uncertain denominator. The estimates are neither debiased nor clipped. The figure projects the corrected 11Q linear vector onto its own integrated direction to display a signed profile.

For a fixed pair of antipodal, fully polarized states in a common corrected basis, fluences F₊ and F₋ give integrated polarized fraction |F₊ − F₋| / (F₊ + F₋). Linear polarization is bounded above by this value. Both shares ≥ 20% imply a ceiling of 0.60. The observed large fractions disfavor that simple balanced model irrespective of timing. This assumes a common axis after correction, comparable calibration and no extra steady polarized component. As a noise check, the off-window standard deviation of projected linear power minus 0.6 I is 0.024–0.041 of the measured I on the four strong pulses. Those controls omit source shot noise, calibration uncertainty and window selection. They do not give a confidence limit on minority fluence.

## Conditional sensitivity and ambiguity

The [replay design](replay.md) was written after the data scores. [Simulations](simulate.py) synthesize independent fields in the two bands on separable spectral and temporal envelopes estimated from each observed burst. They start at the aligned complex-voltage stage and use white receiver noise. The trials condition on having located the event and chosen the bands. They omit full propagation, quantization, finite transition bandwidth and selection effects. Each of 13 arms has 80 five-burst realizations, 20 per width. The same seeds pair arms. The discovery duration is fitted anew each time. The joint criterion uses the anchor and at least two fresh passes.

| Mechanism | Joint passes / 80 |
|---|---:|
| Shared random bits, Gaussian field | 39 |
| Same, independent arcsine quadratures | 39 |
| Same, chaotic Chebyshev quadratures | 39 |
| Twice the Gaussian-arm source power | 43 |
| Fixed feed mixing and gain imbalance | 40 |
| B delayed by two frames | 4 |
| Independent bits between bands | 0 |
| Constant polarization | 0 |
| Unpolarized emission | 0 |
| Geometric-dwell orthogonal modes | 12 |
| Smooth periodic angle swing | 37 |
| Repeating eight-cell timer | 40 |
| Clocked receiver rotation of a steady polarization | 39 |

The three shared-bit carrier models each recovered the injected duration in 20, 19, 0 and 0 of 20 trials at 16.384, 21.845, 32.768 and 43.691 µs. Simulated quadratures for the chaotic arm follow x → 2x² − 1 with fresh starts every 128 samples. The independent arcsine arm matches the marginal. These small paired experiments show no measured benefit from chaotic innovations. Equal aggregate counts do not imply identical records. At the two long durations joint recovery was ineffective even for the intended signal, so the primary negative result alone offers little constraint there.

In successful chaotic trials, 274 of 3,006 full fitted cells in passing fresh bursts disagree with the injected state at cell midpoint, after allowing an oracle to choose the global sign per burst. This includes weak edges and excludes failed events. It is a conditional state-recovery diagnostic. There is no payload decoding, error correction or transferable absolute bit convention.

The receiver control rotates (X,Y) to (−Y,X) upstream of the simulated differential delay and additive receiver noise. It exactly reproduces the source-switch model for this sky signal. Ordinary mode changes and smooth swings also sometimes pass. A positive recurrence would need independently instrumented observations and further tests of information content. [Trial records](trials.csv) and [totals](sensitivity.csv) keep gate crossings distinct from recovery of an injected duration.

## Reproduction

Run in this directory with Python, NumPy and SciPy. `python verify.py` uses only the compact files, reconstructs the receiver from the per-burst NPZ products, checks the plan digests, rotation invariance and archive statistics, verifies all trial decisions and reruns 13 example trials. `python verify.py --all-trials` repeats all synthetic realizations. Keep assertions enabled. To include a comparison with every original cached byte range and recompute the raw reduction, add `--raw` and install Astropy.

The per-burst NPZs store the two on-pulse Stokes arrays with shape (2, 14, 96, 4), the 48 B off-pulse scores and the fitted A signs. `archive.npz` stores the integrated frequency and IQUV arrays, control-window sums and on-window profiles. Full raw files and cache contents are excluded.

For a rerun with the original ranges available online, use the commands below in a working copy. Requests is required for downloads and Matplotlib for the figure. The retrieval scripts write their manifests. Retain the original manifests and lock for comparisons. The original run used Python 3.14, NumPy 2.4, SciPy 1.18, Astropy 8.0 and Matplotlib 3.11. Set `OPENBLAS_NUM_THREADS=1` to limit local CPU usage. Different linear algebra libraries can choose a different global sign or break numerical ties differently.

```sh
python voltage.py
python study.py train
python study.py validate
python diagnostics.py
python calibrated.py
python simulate.py
python figure.py
python verify.py --raw --all-trials
```
