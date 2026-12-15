# Where a weak command becomes readable in the full oscillator

**The selected setting reached 98.27% expected correct decisions on new initial states and on continuous streams.** Simply stretching the pump cycle barely helped. Increasing the damping of the unwanted oscillator and maintaining enough excitation made a much larger difference. We charged every weak output as a lost sign.

![Expected scores for all 64 configurations and the subsequent 32-packet streams. The selected cell has 8 times the cycle length, double the integrated damping and 1.5 times the integrated pump coefficient.](sweep.png)

## What is being compared?

The [original simulation](../pump_kick/README.md) solves a switched pair of nonlinear oscillators from [Kuznetsov, Kuznetsov and Sataev](https://doi.org/10.1134/S1063784210120017). It changed the natural frequency once, for a single free interval, adding less than 5.625° of phase. A three-reading decision omits the third of four samples and cancels an unknown linear drift. The ideal law worked well. The original equations yielded only 71.84% expected correct on one ensemble even before accounting for very weak output.

Here we count any of the three readouts with first-oscillator radius below 0.1 as an erasure. Otherwise we assume independent Gaussian errors of 2.8125° per phase measurement. We integrate the probability of reading the right sign over that noise. The percentages describe an expected fraction of scheduled commands. No message was sent in hardware.

## The role of each change

With cycle duration multiplied by S, divide all extra acceleration coefficients by S, then multiply linear damping by A and pump amplitude by K. Thus A and K compare the coefficients integrated over a stage. The natural frequencies stay fixed.

* **Duration alone missed the prediction.** At A = K = 1, increasing S from 1 to 8 moved the scheduled score from 63.76% to 65.32%. The RMS of the uncommanded phase statistic among usable packets went from 28.09° to 27.19°. The forecast required five percentage points and half the RMS.
* **Damping alone can extinguish the reference.** At S = 8, A = 2, K = 1 the RMS fell to 1.09° but only 70.5% of commands retained usable output. At K = 1.5 the RMS was 1.21° and all commands were usable. This was the highest [screening score](grid.json), 98.27% on 4,096 starts per setting.
* **There was a speed tradeoff.** At the original duration, A = 2 and K = 1.5 already gave 95.28% on the screen. The preselected winner uses eight times the cycle duration. Its single command changes frequency by about 0.049% for eight times as long. The search ranked sign accuracy. It did not optimize rate, bandwidth or energy. A stronger ordinary phase input can replicate the [ideal erased comparison](../missing_phase/README.md).

## New initial conditions and consecutive commands

We [fixed the choice](choice.json) before generating 8,192 new starts, settling for 64 cycles and evaluating both signs independently. We then simulated 32 successive commands per start with no oscillator reset. Protocol duration is four pump cycles per sign. The continuous results cover 262,144 commanded packets per setting, with the same sign sequences on the two designs.

| Validation quantity | Original | Selected |
|---|---:|---:|
| Available signs in paired test | 14,228 / 16,384 | 16,384 / 16,384 |
| Uncommanded statistic RMS on usable starts | 28.17° | 1.23° |
| Signed change within 25% of the ideal response on usable pairs | 38.54% | 100% |
| Correct per scheduled sign in paired test | 63.95% | 98.27% |
| Correct per scheduled sign in continuous test | 64.01% | 98.27% |
| Continuous test if angular noise scales inversely with radius | 64.24% | 99.98% |

All 32 selected packet positions gave 98.26–98.29% at fixed angular noise. The stricter 0.5 amplitude floor gave the same paired counts. The ideal passive comparison with a known slot clock, no amplitude losses and the same fixed phase noise gives 85.75%. These results assume an external phase-controlled pump and a fixed actuator limit. They cannot establish a preference over every conventional transmitter.

In the unforced selected system, all 256 checked trajectories showed positive finite-time growth. The median log separation per return was 0.69313 at both perturbations, close to ln 2. The central 90% spanned 0.69038–0.69579. This is consistent with the expanding phase model. A finite growth measurement cannot prove the nature of the attractor.

## Reproduce

[Protocol](protocol.md) · [Independent results](validation.json) · [Computed endpoints](packets.npz) · [Verification digests](result_lock.json)

Run `python -B verify.py` offline to recompute selection, phase probabilities, aggregate stream counts and growth summaries. Add `--full` for DOP853 integration from eight resolved starts per setting. The largest disagreement in the decision angle was below 0.000068 rad. A second check doubles the RK4 sampling rate on 256 starts per setting. Both comparisons use the same starting states after settling.

To repeat all integrations run `python -B sweep.py` and `python -B validate.py` with PyOpenCL and an FP64 GPU. The original run used a GTX 1080. The grid script expects an exact selection match on the original device. Other math libraries may yield different long trajectories after settling. Preserve the recorded forecast for the independent check. Run `python -B figure.py` for the plot.
