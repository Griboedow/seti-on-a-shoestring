# Can a locally synchronized laser expose a weak command?

**The two measured laser intensities support a common reference. Minimizing the remaining variance did not give the best message reader.** In the filtered example a calibrated difference of simultaneous intensities reproduced 99.5% of the variance of the plotted output on 15 later cells. A gain chosen to minimize residual power reproduced 76.6%.

These are [published laboratory traces](https://doi.org/10.1038/s41467-021-23527-9). Spitz and colleagues modulated an existing chaotic laser with a digital input and drove a second, matched laser with its light. Their transmitter and receiver were about a meter apart. The receiver obtains a physical estimate of a fluctuating carrier. The original demonstration used a 0.5 Mbit/s command at a wavelength of 5.7 µm. Quantum cascade is the laser technology. The measurements here are classical intensities.

## Calibrating on the first 40%

We inferred a reference delay and gain from the two intensities alone. Separately we used the first 8 or 10 command labels to learn two pulse shapes. We then read 12 or 15 later cells, using the same clock, without updating either fit. [First protocol](protocol.md) · [Reference checks](reference.csv) · [Decoding](decoding.csv)

| Figure 1 | Fitted shift | Later correlation | Reduction in mean square | Balanced bit accuracy of residual |
|---|---:|---:|---:|---:|
| b, synchronization | −170 ns | +0.659 | 40.7% | 55.6% |
| c, anti-synchronization | −60 ns | −0.933 | 84.1% | 44.3% |
| d, filtered comparison | −20 ns | +0.926 | 85.8% | 53.4% |

The shift describes the displayed curves. Negative means sampling the receiver earlier. The drawing in b gave −140 to −170 ns across four reductions. No incorrect cyclic pairing of cells suppressed more power in any panel. These controls reuse the same data. The expected negative sign failed in d. The paper describes reversal of a filtered receiver trace for comparison. The displayed d intensities are positively correlated, so one cannot assign the hardware sign from this panel alone.

Our primary decoder on d got 10/15 right. Each single-channel pulse-shape detector got 14/15. All 126 deliberately mispaired comparisons met or exceeded our paired balanced accuracy. The four later ones ranked ahead of every blank using the paper's purple curve, yet the learned decision threshold missed three of the four. The learned residual and purple decisions agreed on 13/15. This failed the [bit prediction](protocol.md). Such short, author-selected examples do not describe the long-run single-channel error rates. The [longer published decisions](../qcl_bits/README.md) show how much can be lost when each trace is reduced to one bit first.

## What went wrong with the gain?

In a [follow-up on the same inspected data](reconstruction.md) we fitted the paper's purple output from two simultaneous plotted paths. The ratio of the two fitted coefficients on the first ten cells was −0.972, close to ordinary subtraction. The fitted slope for minimizing the residual variance was +0.800, which would subtract too little of the second trace for this purpose.

| Predictor of published output | R² on last 15 cells | Errors using printed threshold on those cells |
|---|---:|---:|
| Red alone | 0.028 | 4 |
| Cyan alone | 0.262 | 4 |
| Sum | 0.130 | 4 |
| Minimum-variance residual | 0.766 | 1 |
| Equal-gain difference | 0.995 | 0 |
| Two free coefficients | 0.9998 | 0 |

All predictors use the first ten cells to set their output scale and offset. The target here is the **plotted reference output**, so this is a reconstruction check with access to a calibration output. The printed threshold and that output together already supply receiver information. A blind receiver cannot assume either. All four [digitizations](fit.csv) met the follow-up reconstruction target. Applying the dashed threshold to the published path missed the third one in the full 25-cell segment, matching the paper's description. The equal-gain version had one extra false positive on the calibration portion.

A plausible reason to use this design is access to an existing irregular optical source, a small command input and a local oscillator that follows the source more closely than it follows the command. The experiment establishes a possible mechanism. It does not show greater range, lower required energy, secrecy or an astronomical counterpart. A pair of intensity records that happen to correlate is insufficient.

## Data and checks

We [digitized](traces.py) the colored strokes of Figure 1b–d. The [source coordinates](positions.csv) include the endpoints of successive subpaths. Cubic segments were evaluated at 16 evenly spaced parameter values. Minor reversals in the drawing never exceeded 4.17 ns. We sorted by horizontal coordinate, collapsed duplicate positions and interpolated. The time grid of 10 ns is a display convention. It does not restore oscilloscope samples. [Threshold comparisons](threshold.csv) and [individual peaks](peaks.csv) refer to PDF points and include vertical plot offsets.

Run `python verify.py` for a complete offline replay from [stored displays](displays.npz) and checks of both [original](plan.json) and [follow-up](reconstruction_lock.json) locks. For the original paths use `python -m pip install --target scratch/deps pypdf==6.21.4` and `python verify.py --fetch`. If the PDF is cached, `python verify.py --raw` checks its SHA-256 digest and repeats extraction without a download. The PDF is not redistributed here.

The arrays are our interpolated adaptations of Figure 1b–d from Olivier Spitz, Andreas Herdt, Jiagui Wu, Grégory Maisons, Mathieu Carras, Chee-Wei Wong, Wolfgang Elsäßer and Frédéric Grillot, [Private communication with quantum cascade laser photonic chaos](https://doi.org/10.1038/s41467-021-23527-9), Nature Communications 12, 3327 (2021). © The Author(s) 2021, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived display data retain the same license.
