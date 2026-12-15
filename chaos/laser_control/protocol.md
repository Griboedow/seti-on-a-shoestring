# Prediction before scoring later responses

## What would justify waiting?

The plugboard has an external, measured drive and a separately measured output. Test one restricted receiver. Does an **unexpected component of the drive** become easier to distinguish at a finite delay than at the simultaneous or late output? Does a nominally chaotic setting improve on a periodic setting and the input port itself at a fixed readout noise? Matching a correlation peak without those comparisons would not establish a benefit from the oscillator.

We inspected the input waveforms, directory metadata, and the first 20 s of response. Pilot response delays and thresholds are exploratory choices. [The lock](lock.json) covers the pilot files, model selection, alignment, forecast and scoring code before extracting any later response columns. It is a local receipt with no external timestamp.

## Matching and separation

The external drive repeats after about 61 s. Use only its first pass for the primary test. At each nominal frequency compare the files explicitly labeled chaos2 and periodic. The third recording documents the archive convention and is excluded from testing. Match the first 6,100 input samples by the largest circular cross-correlation, at integer 10 ms resolution. Use the same input time in both modes to within this alignment. Each circuit's own measured input defines its innovations.

With zero-based times in each mode, train on targets 80–1939 inclusive. In the first pass, retain aligned targets only when **both** times are in 2100–6039 inclusive, leaving room for every earlier context and later forecast. Use the two resulting contiguous regions B and C. For a single region split at its midpoint dropping 80 targets on each side. All test windows are separate from the training histories and responses. Report a supplementary comparison of samples 2100–3839 against their second presentation 6,100 ticks later in each mode. The same drive repeats, so it is a reproducibility check only.

## One scalar observation

At nominal frequency f Hz, end the known history a rounded quarter cycle before t. Use ceil(150/f) past samples of the input u to predict u at t and each delay h. Let q be the measured u(t) minus its forecast. The short unpredicted component is the observable signal of interest. For the output y, predict y(t+h) from both input and output histories ending at the same time. Let r be the observed output minus that forecast. All predictors are linear ridge fits with pilot-centered, unit-standard-deviation features and a 0.001 penalty on mean squared error, with unpenalized intercepts.

Fit a separate slope g = sum(q r) / sum(q²) at each delay on the pilot. Use only sign(g r) to infer sign(q) from one output sample. Balanced accuracy averages correct fractions for the two true signs. The receiver has ideal access to the prior input and output history. The direct comparison predicts the external drive itself at the readout time from the same prior input history, so r=q exactly at zero delay.

For an additional independent readout error S and a command-path error U carried through the **same slope** g as the putative signal, the modeled equivalent input RMS is

```
J² = mean((r − g q)²) / g² + (S/g)² + U².
```

All quantities are measured in volts at the recorded ports. The primary comparison assumes S = 20 mV and U = 10 mV. Select the least J on the pilot at h=1–40 ticks in the chaotic setting. Give each periodic and external-drive comparison its own best h=0–40. Keep the 0 and 60 tick output scores as immediate and late checks. Forecast coefficients, gain sign, scale and lag never change in B and C.

## Decision and diagnostics

For each frequency require both later portions to reach balanced accuracy ≥0.55 and exceed immediate and late output by ≥0.03. Compare the lower accuracy of the pair to the maximum of the corresponding minima across the three frequencies under 999 independent circular shifts of each held-out prediction series. Exclude shifts within 59 samples of identity in either direction. Require an upper plus-one rank ≤0.05. This control retains the temporal structure within each series. It cannot remove a shared physical drive. There are far fewer independent events than sample rows.

An operating-mode advantage additionally requires both portions to beat the periodic setting by ≥0.03 in accuracy and reduce J by at least 20% relative to **all** of that periodic setting, direct instantaneous readout and selected delayed drive readout. A matched ordinary linear gain with the same residual and noises necessarily has identical J.

For context, repeat the calibrated comparison at S of 20, 100 and 250 mV and U of 0, 10, 50 and 200 mV. Average the Gaussian sign probability around each measured margin with added variance S² + g² U². These are hypothetical extra errors, with no claimed hardware calibration. Report the readout-noise crossover above which J beats a direct unity path if |g| > 1. Also predict q from the next h drive forecast errors using the same ridge procedure on the pilot. Large held-out R² indicates that the continued waveform carries the input detail itself. This diagnostic uses future drive samples unavailable to the decoder.

## Limits

The source [experiment](sources.md) applied a continuous narrowband waveform. The recorded input may differ from the actual voltage delivered at the oscillator's internal node. No randomized isolated kick, measurement of net actuation energy, or independent classification of dynamics during forcing exists in this test. A fitted gain is a predictive projection. A causal small-signal derivative or Lyapunov exponent would require additional evidence.

