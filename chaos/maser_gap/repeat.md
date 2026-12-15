# Can we read a much smaller change than we can recognize?

## Known results and independent prediction

All retained A–C frames reached saturation at π/32 for the three main readers. The predicted five-point advantage at π/128 failed. On the exploratory π/512 setting the joint scores were 166/192, 119/192 and 157/192 for negative doubling, passive response and four-read reversal respectively. We also failed the [first orientation forecast](orientation.md). The archived single-station cross hands are nearly equal instead of conjugate. On the JB–WB baseline the two stations' phase proxies matched the **conjugate** of their respective archived RL within 0.56° RMS, much better than the literal orientation. This is an empirical convention check, without absolute sky angle calibration.

Before reading any visibility in D–F, use later sections of IDI3 at the first times and 1-based inclusive row ranges below. The chosen endpoints were checked for time, baseline and source only. The six windows are disjoint in integration time. All are in the same pass. These later windows are close to each other on the scale of source and instrument changes.

| Window | First UTC on 8 June 2006 | Rows |
|---|---|---|
| D | 03:16:44.125 | 50579–55186 |
| E | 03:28:40.125 | 56627–61234 |
| F | 03:40:00.125 | 62351–66958 |

Use the [original](protocol.md) aperture for C (channel 325 ±1), station weights, masks, comparisons and nonoverlapping 16-second blocks. Conjugate both archived same-station RL columns for all new phase trials. No phase fit. Apply the [baseline proxy audit](orientation.md) at the retained three positions before interpreting the phases. Require ≥24 complete cross checks per interval. Expect RMS under 2° against the conjugate at both stations throughout, with RMS above 10° against the printed orientation. Report the +90 comparison as well. If the check or original exposure gate fails, show the conditional counts and withhold the physical interpretation.

1. For measured disturbances and a known upstream change of ±π/512 (0.3515625° in relative phase or 0.17578125° in ideal position angle) predict pooled joint accuracy ≥80% and ≥15 percentage points over a single passive kick. Require ≥5 points over reversal on the four-visible subset for a separate, stronger forecast. Use both signs on every surviving packet. Count exposure losses separately. Include the double passive budget and the fraction controls. Compare all three doses of 1, 1/2 and 1/4 of the responding component at this fixed kick with the original 1/10 stress. Use the other four input sizes only for the response curve.
2. **Recognition requires more.** At this kick the predicted residual is ±π/128. Multiply the two harmonic orders in the original rule by 16, giving −cos(128R) and cos(32R). Retain thresholds 0.35 and 0.4, sign agreement ≥0.8, minority ≥0.2 per arm, all three windows and both comparison vetoes. Use the two fixed comparison tracks and reflected timing. Expect no common native pass. Include the original π/32 native template as a check.
3. At each of these two template scales use 64 new shared and independent sign placements with generator [3507, window index starting at zero], a one-packet slip, JB-only change, uniform residuals and the alternating counter. Expect ≤2/64 shared joint passes for the fine template and ≥48/64 for the coarse one, with ≤2/64 independent passes on each. A full-size injection flips the sign of the first harmonic term exactly at either scale, so repeated signs cannot average away its loss to noise. Keep the fractional cases. All motion is simulated on the measured polarization product. No direct inference about the transmitter follows.

These forecasts are descriptive thresholds in one selected source. They are separate from the first forecasts. Neither agreement between sites nor correlation with an injected waveform establishes an astronomical message.
