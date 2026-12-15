# Will an unknown clock predict a changing doublet at new times?

## What is new

The [pilot](../findings.md), [extension](../extension/README.md) and [GJ 180 follow-up](../gj180_plan.md) results are known. [Harp et al.](https://arxiv.org/abs/1506.00055) searched for autocorrelations. [Ciblat et al.](https://perso.telecom-paristech.fr/ciblat/docs_recherche/articles/ieee_it_jui_2002.pdf) study blind estimation of symbol rates from cyclic correlation. A [differential reference link](https://arxiv.org/abs/1303.3177) motivates the paired waveform. The new prediction is that a joint delay and cycle found without knowing the source waveform, symbol phase or frequency boundaries will transfer **unchanged** to fresh samples in the same pointing and will lose to the target in each comparison direction. All clocks refer to the receiver. Detected intensity has lost the carrier phase and the sign of a coded copy.

## Files and split

Use the eight stars with at least 120 eligible quantization-aware cells and an available prediction in the two earlier samples. Each has one six-scan sequence. Use all three target/comparison pairs at the original 2,048-sample blocks 64, 160, 256, 352 for discovery. The original measurements guided the design. Before retrieving any follow-up power write the ranked choices and SHA-256 lock for every real and sham pointing. Then read blocks 36, 132, 228, 324 from the same files at the same channels (1024–1535). They are disjoint from all earlier windows including GJ 180. These are withheld times within known scans, not independent observing dates.

## Unknown timing

Apply the [quantized channel mask](../quantization.md) exactly as before. Form 63 tiles, each 16 channels wide, starting every eight channels. No wrapping at band edges. Let h be the interval between a reference and its copy in **samples**. Search h from 6 through 64 on the union of a quarter-sample grid and a grid spaced by 0.25 cycle in 1,920 samples at frequency 1/(2h). This bounds both delay mismatch and cumulative frame phase drift. Linear interpolation in lag approximates a fractional delay. The modulus of the cyclic coefficient handles arbitrary initial frame phase separately in each window.

For each normalized tile x, form p(d,t) = x(t) x(t+d) for 0 ≤ t < 1920. Let A(d) be the mean product. At each test h let C(d) be the magnitude of the mean of [p(d,t) − A(d)] exp(−iπt/h). Score each window by the smaller of

1. C(h) − [C(h−2) + C(h+2)]/2, demanding a local peak at the expected half-cycle delay.
2. A(h) − max(0, A(2h)), demanding positive copying and rejecting simple full-cycle repetition.

Use the median of at least three finite windows per scan. Use a tile only when all six scans have a score. Each split requires at least 48 of 63 tiles. Compute T as median target score, B as median comparison score and D as median paired target minus comparison. Choose the cell maximizing min(T,D) in discovery, breaking ties by tile then increasing h. Score only this choice for a detection in the new samples. Compute held-out ranks on the entire eligible bank, counting ties against the choice.

## Gates and controls

Require positive target scores above the corresponding comparisons in **all three** new pairs. Require upper rank fractions ≤0.05/8 for both T and D and >0.05 for B. Missing coverage is inconclusive. The factor eight charges for eight predictions. These are descriptive cuts because nearby cells overlap and the background varies with frequency.

For a selection-aware diagnostic rerun the full grid selection for each of the eight possible target/comparison swaps per star, retaining that same assignment for the new times. Compare the observed maximum held-out min(T,D) across stars with all 8⁸ assignments, counting ties against the real labels and assigning missing tests minus infinity. Report the exact fraction by multiplying the fractions strictly below the observed maximum. This conditional reference preserves correlations within scans. Pointing order, persistent interference, and selection of these stars can violate exchangeability. It cannot certify a detection. Inspect any passing case for leakage across directions, neighbouring frequencies and repeated clocks in unrelated stars.

## Receiver checks

For every star inject eight different off-grid half-durations into targets. Use h = 7.31, 9.73, 15.48, 20.23, 26.86, 37.41, 47.73, 61.19. Cover two exterior tiles, original tile centres and positions straddling old boundaries, with start indices in eight-channel units 0, 9, 18, 27, 35, 44, 53, 62. Give overlapping neighbours half amplitude. This models flat emission over one tile at the normalized envelope stage, before unit rms rescaling. Use random continuous phases and integrate rectangular chips over each sample. A reference has round(h) chips. Test copied tent dynamics at 0.5 and 1 input rms, copied independent uniform noise at 1 rms, unpaired noise, the paired tent in both directions and a 1% longer half-duration in the follow-up. For every case rerun the complete selection and validation. Count a recovery only at the original tile, within 0.5 sample and 0.5 cycle of the injected clock over 1,920 samples. Show wrong-location passes separately. Compare the full search with a receiver given the nearest clock and tile in advance. These are conditional sensitivity trials, with no inference about transmitter power or population frequency.
