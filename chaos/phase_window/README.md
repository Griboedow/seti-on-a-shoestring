# A small phase command has a limited time to grow

**An input of ±0.352° reached ±90° after eight ideal phase doublings.** In a replay using actual phase residuals from a Voyager 1 pointing, both bit signs were distinguishable for every one of 120 overlapping sample pairs even with the chosen disturbance bounds. With the same small input and no gain, half of the 240 hypothetical decisions were robust. A conventional gain stage with the same expansion and noise produced exactly the same result as doubling.

![The signal becomes resolvable around seven steps. The error radius grows until it overwhelms the signal.](window.png)

## What was measured and what was simulated?

The [voltage analysis](../return_phase/README.md) measured how the received phase drifted in a known spacecraft pointing. We kept its [late complex projections](../return_phase/projections.csv) and frozen correction. The actual residuals include receiver noise and any propagation and fitting errors. No oscillator command, expansion rate or transmitter disturbance was measured. All the interventions below are hypothetical. We made the [plan](plan.md) after seeing the phase coherence results. No telemetry was decoded.

Treat a measured phase difference between two corrected samples as additive error at readout. Give the sender a known phase state, a single bounded command and a choice of two signs. In the doubling model each update doubles the phase deviation modulo one turn. In the linear comparison an amplifier doubles an unwrapped control variable before output modulation. Cap the desired final offset at a quarter turn by reducing the input for longer delays. Assume the receiver has a reference at the start of each pair. A command at an unknown, uniformly random phase without a reference could carry no observable information in this model.

The adversarial uncertainty starts at 1/16384 turn (0.0220°), with at most 1/32768 turn added at each update. The receiver checks the sign of the sine of the final relative phase. A **robust decision** stays correct for every error within those limits in addition to the measured residual. These fractions describe the chosen decision rule on a short record. They are neither independent bit trials nor estimates of a general error rate. A zero means the rule has no guaranteed correct outcomes under that bound. Random guessing remains possible.

| Updates | Time in this replay | Nominal offset | Uncertainty radius | Robust / tested signs |
|---:|---:|---:|---:|---:|
| 1 | 22 ms | 0.70° | 0.055° | 130 / 254 |
| 6 | 132 ms | 22.50° | 2.10° | 200 / 244 |
| 7 | 154 ms | 45° | 4.21° | 235 / 242 |
| 8 | 176 ms | 90° | 8.43° | 240 / 240 |
| 9 | 198 ms | 90° | 16.86° | 238 / 238 |
| 11 | 242 ms | 90° | 67.49° | 158 / 234 |
| 12 | 264 ms | 90° | 134.99° | 0 / 232 |

The update duration of 22.020096 ms comes from the archive averaging interval. It is an illustrative mapping, with no universal optimum in milliseconds. At step eight the best of 32 neighbouring tones yielded 57.5% and the separate HIP 113357 observation gave 50%. That observation was made at a different time and band. With the initial uncertainty increased to the full input range the robust result at step eight was zero. An unrestricted ±90° output command achieved 100% on the Voyager residuals at every tested lag.

## When is this worth using?

The useful resource is a powered device with predictable finite-time expansion already available and a weak actuator upstream of it. One must know or measure the starting state, command it more accurately than the separation being introduced, wait for the expansion, then read the output before drift dominates. In a long series the costs of synchronization, reset and phase references matter. A large direct modulator or ordinary amplifier may be simpler. This calculation gives no radiated-power saving. Chaotic dynamics alone do not help a receiver recover phase discarded by power averaging.

The exact bounded-error result under a Gaussian readout is in `Griboedow/chaos-attractor-lab`, `docs/frontier-control-channel.md`. [All delays and arms](decisions.csv) are reproducible offline with `python replay.py`, `python figure.py` and `python verify.py` in the [project environment](../../requirements.txt). The [verifier](verify.py) independently evaluates the nominal phase and both disturbance endpoints.
