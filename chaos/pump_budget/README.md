# A cheap command on a costly oscillator

**An existing power source matters.** In two simulated designs, the change in stiffness used less than 0.01% of the positive mechanical input over each four-return packet on average. The external pump supplied over 99.9%. Compared with leaving the same device running without commands, the estimated increase in net work was about 0.004% for either design. The simulations do not resolve even its sign reliably.

![Expected misses, positive mechanical work and information per unit time for the original, fast, slow and repeated-input designs.](budget.png)

## Slow, fast, or eight attempts?

We used [the two-mode equations](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=2) with the [same modifications and three-angle receiver](../pump_window/README.md) as the earlier parameter screen. The new [protocol](protocol.md) fixes 1,024 new starting states, 64 settling returns and 16 consecutive inputs per state. It charges the transition from the end of one packet to the start of the next. The oscillator keeps evolving through the omitted measurement. Every measurement has independent angular noise with standard deviation 2.8125°. Any required radius below 0.1 erases that command.

| Setting | Carrier periods per input | Expected correct | Net work | Positive work | Mutual information per input | Bits per 1,000 periods |
|---|---:|---:|---:|---:|---:|---:|
| Original | 64 | 63.81% | 29.57 | 31.21 | 0.144 | 2.25 |
| Fast, stronger damping and pump | 64 | 95.26% | 147.94 | 155.93 | 0.725 | 11.33 |
| Slow, same integrated coefficients as fast | 512 | 98.27% | 151.65 | 159.85 | 0.874 | 1.71 |
| Eight identical fast commands | 512 | 99.984% | 1,183.74 | 1,247.66 | 0.998 | 1.95 |

The slow setting costs 2.50% more net work per sign and draws 12.81% as much mean net power as fast. Fast carries 6.64 times as much information per unit time by this measure. Repeating eight times at the same duration as a slow sign reached the highest accuracy at 7.81 times its positive work. This comparison relaxes the single-action limit. It includes a fair tie-break and exact voting probabilities conditional on each stream. Only the original setting lost packets to the amplitude cut. An unloaded passive oscillator at the same detuning reaches 85.63% on a uniform phase ensemble with no erasures.

The channel calculation combines the empirical conditional probabilities of negative, erased or positive output for the two inputs at equal prior probability. Dividing this single-symbol mutual information by time supplies a rate comparison. Stream memory, coding, bandwidth and receiver power would matter for channel capacity.

## Running versus writing

In the [work balance](protocol.md#work-convention), all energies use equal unit modal masses and are divided by ω²/2. Net work allows full return of negative work. Positive work supplies each positive jump and the positive part of instantaneous pump power, with no recovery. For the slow setting, the three mean losses per input were 126.393 from nonlinear damping, 8.419 from damping the first mode and 16.836 from damping the second. They account for the large supply even if no information is written. The [endpoint bound](../pump_bound/README.md) covers only two of these damping intervals in a shorter time span.

| Mean per scheduled input | Fast | Slow |
|---|---:|---:|
| Positive stiffness work | 0.01104 | 0.001445 |
| Fraction of positive supply | 0.00708% | 0.000904% |
| Change in net work from leaving the pump running | +0.00565 | +0.00598 |
| Standard error over 1,024 paired trajectories | 0.03836 | 0.00535 |
| 5th to 95th percentile of paired changes | −2.114 to +1.997 | −0.263 to +0.297 |
| Change during one return from the same state | +0.01137 | −0.00038 |

In the last row each controlled return is compared to one with no input starting from the same state. The preceding rows compare entire streams whose states can diverge. Both differences include changes in subsequent pump work. The direct switch cost alone would miss those changes. The device would make sense under this model if the oscillator were already operating, the actuator could only produce one weak input and the readout were precise. Neither the cost of operating a real pump nor its output into a load is known. A regular transmitter with more control authority could also realize the same symbol response.

## Reproduce

Run `python -B verify.py` offline to recompute the [summary](summary.json) from [integrated records](integrals.npz). Use `--cpu` for an independent DOP853 check in physical velocities with separate quadrature on four starts per setting. The maximum difference in work across these checks was below 0.000089 relative to the larger of one and supplied positive work. Doubling the RK4 sampling rate on 32 starts per setting gave a maximum difference below 0.000113. The largest normalized energy imbalance across all returns was below 0.0000044.

Run `python -B engine.py` with PyOpenCL and an FP64 GPU for all integrations, then `python -B score.py` and `python -B figure.py`. The original run used a GeForce GTX 1080. Exact long trajectories can depend on the device math library. The [forecasts](forecast.json), [model](model.json) and [outputs](result_lock.json) have separate digests. The field order of each per-stream work vector is given in [engine.py](engine.py). Start and end entries there sum the individual return energies per packet. The stored boundary states allow a separate check of the total energy change.
