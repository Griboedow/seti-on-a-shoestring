# Test the receiver once more against simple mimics

The first run recognized 95 of 96 covered repeating nine-symbol cycles, 26 sticky chains and seven sequences of independent held symbols. All seven independent examples and 26 sticky examples used the native sample rate. Several signals injected into both directions also passed. As in the [ATA autocorrelation survey](https://arxiv.org/abs/1506.00055), a periodic pattern is a relevant alternative. Here we explicitly target near-independent adjacent symbols, complex restrictions at longer histories and no strong repetition. We checked the previous search and local reports. This revision is motivated by the original simulations. Application to the known real survivor is retrospective.

Freeze these additional cuts before drawing new controls. Keep the primary decisions unchanged. For each primary survivor, in **each** later target and using the selected averaging width:

1. On the quantized sequence measure the pooled next-symbol entropy conditional on just the previous symbol, without crossing gaps. Require at least 90% of the uniform alphabet entropy. This deliberately sacrifices some genuinely persistent codes.
2. On the averaged real-valued sequence centre each window. Pool products across windows and divide by the total squared norm at lag zero. Reject a maximum absolute correlation of 0.35 or more over lags 2 through 48. A fixed short cycle is the intended target of this veto.
3. Require the previous paired comparison gain over the run-length predictor to be below 0.01 bit per symbol.

Use the same 112 calibration placements, all original simulation types and amplitudes with independently seeded width, phase and data. For a new nuisance, use the same generator as the ternary constraint but let a random physical choice between its two allowed outputs replace the supposed payload. The resulting probability laws coincide exactly. This is an independent draw from that same process. Evaluate original and revised gates in pairs. No threshold changes after this trial.
