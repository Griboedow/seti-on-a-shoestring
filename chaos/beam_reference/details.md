# Beam measurement notes

## Direction and loss of lock

The direction labels describe the first large sweep. Both records turn around. The primary panel uses all strong groups with only the upper tone commanded, including a period that can still involve feedback. The author [postprint](https://orbi.uliege.be/bitstream/2268/330596/1/2025_THHMExp.pdf), §5 and Figs. 16–18, describes releasing the phase-locked loop, sweeping and losing the subharmonic response. The control settings tell us which tones were commanded. They do not establish the exact time of release or independently randomized phase.

| Quantity | 006 | 007 |
|---|---:|---:|
| All complete groups | 451 | 450 |
| Upper tone alone, common sensor support | 228 | 225 |
| Strong / faint / intermediate or mixed | 76 / 148 / 4 | 73 / 147 / 5 |
| Strong in first fifth / last fifth | 46 of 46 / 0 of 46 | 45 of 45 / 0 of 45 |
| Concentration of $3q-p$ when strong | 0.958 | 0.974 |
| Concentration of $3q+p$ when strong | 0.003 | 0.036 |
| Concentration of $3q-p$ when faint | 0.042 | 0.018 |
| Mean cosine of one-step change in $3q-p$ when strong | 0.989 | 0.970 |
| Mean $\cos R$ / corrected / shifted correction | 0.98956 / 0.98900 / 0.98929 | 0.99324 / 0.99379 / 0.99367 |

Here $p$ comes from the amplifier input. Concentration is the magnitude of the mean unit phasor over slots 0, 1, 3. It favors the ordinary positive 3:1 phase relation while the response is strong. The sign comparison uses the stated demodulation frequency and time origin. Very small amplitudes make phase unreliable in the faint panel. A low concentration there need not mean that a well measured oscillator randomized its phase.

**Descriptive follow-up after scoring.** To explain the direction reversal in the last fifth, [revisit.py](revisit.py) compares a hold at 105–110 s, the outward sweep at 115–120 s and passage through 67.32 ± 0.50 Hz after 140 s. The outward intervals go from 68.44 to 70.78 Hz and 66.56 to 64.22 Hz, respectively. Near the original command frequency on the way back, the median input amplitude still agreed with the hold to within 0.001%. Median laser amplitude fell from 0.493 to 0.000044 m/s and from 0.492 to 0.000126 m/s. The load changed too. The force was 4.67 versus 3.29 N and 4.69 versus 9.83 N. This is consistent with the authors' reported hysteresis. A hold and a return sweep have different histories and rates. These [revisit summaries](revisit.csv) have no role in the frozen test.

## What was independent?

On the high-only strong groups the maximum score gaps computed using force instead of command rose to 0.0515 and 0.0075. Using terminal voltage gave 0.0363 and 0.0133. All stayed below the 0.10 separation threshold. The two sensors contain the loaded shaker's own dynamics. The low-only control supplies 159 and 177 strong ticks. The high-frequency force then reached median amplitudes of 2.43 and 2.42 N while the corresponding input to the amplifier was below one microvolt in the fit. This comparison establishes a plausible ordinary confound. It does not independently allocate distortion between the electronics, mechanics, transducers and feedback loop.

All phases are local sinusoidal fits using the command's zero crossings for the base frequency on a common time axis. That shared fit and the assumed order of the harmonics limit the independence of phase estimates. Early command feedback uses the laser itself. A pure single-tone command can be emitted in either closed or open loop. The predicted upper bound applies only to the two specified tripled cosine scores on the selected groups. Multiplying the phase by three discards full 120° branch changes. Other measurements, including a measured abrupt drive change followed by sufficiently resolved transients, can address different questions.

## Reproduction

[The plan](protocol.md) gives the measurement gates and formulas. Readout time was fixed at 100 ms per slot with no search over rates. [Support](support.csv) includes discarded partial groups, setting gates and sensor coverage. [Amplitude](amplitude.csv) summarizes individual ticks, including slot 2. Ratios are medians of tick ratios. Numerals 1 and 3 refer to harmonic order relative to the putative base frequency. Ratios with a very small denominator mainly indicate that a frequency is absent. [Phase](phase.csv) uses the disjoint groups. D1_deg and D3_deg are RMS wrapped values of $D_1$ and $\Delta^3p$. The column vs_input gives the concentration of the reference phase minus the input phase across all four reads.

[measure.py](measure.py) checks the source channel paths and computes packet contrasts. The compressed archive retains $R,D_0,D_1$, the cosine of the first phase increment mismatch and the real and imaginary parts of three group averages for each reference. These are averages of $\exp i(3q-p)$, $\exp i(3q+p)$ and $\exp i(p-p_{\rm input})$. [score.py](score.py) rebuilds the phase table. [verify.py](verify.py) checks the [digests](digests.json), tests the algebra with wrapped phasors and synthetic nonuniform sampling, independently counts simulated decisions by chord distance, and verifies all phase summaries offline. The raw option independently replays the reduction and checks the support, amplitudes, follow-up and saved packet contrasts against the original three records. The author's [file metadata](https://api.figshare.com/v2/articles/28248767/versions/1) lists two files named rec1_007.mat. The beam file is ID 52122050. No downloaded software is executed.
