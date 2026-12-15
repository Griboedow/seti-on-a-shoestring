# Why would anyone choose a chaotic carrier?

**The engineering case depends on what the emitter can control.** The most favorable case we have found is an already powered, repeatable nonlinear oscillator with a weak input, a bright output and a short interval before the next disturbance. A small input might then steer several observable states. No examined astronomical source has demonstrated control of that kind.

A signal can look irregular for three different reasons. The emitter can generate a deterministic chaotic sequence. A deliberately encoded signal can ride on naturally irregular light. Propagation can scatter any signal into a complicated pattern. These require different measurements.

## What to look for first

| Constraint at the putative transmitter | Useful measurement | Where we found some of it | What is still missing |
|---|---|---|---|
| Only a small initial adjustment per word | Predictable expansion with sufficient coordinate precision | [Four signs and one parity choice](word_channel/README.md) encode any four-bit word in a model. [Exhaustive enumeration](word_bank/README.md) bounds recovery in that family. | The actuator must reach one of 16 narrow intervals. A periodic oscillator can also encode a word in one setting. |
| A weak actuator on an existing emitter | A delayed response larger than the direct drive and distinguishable from ordinary gain | A [triggered laser](controlled_response/README.md) responded after the drive subsided. A [chaotic circuit](laser_control/README.md) retained the sign of a changing drive. | Neither demonstrated better command discrimination than the strongest direct or periodic control. |
| A fluctuating carrier with no clean replica | Short-term prediction or simultaneous references | [Measured chaotic laser light](reference_prediction/README.md) supported a nonlinear forecast. The [B1937+21 scattering tail](reference_age/README.md) had a usable prompt reference after calibration. | A known waveform performed better in the laser experiment. A common rotation of both pulsar paths cancels. |
| Little freedom to change power | Significant polarization in a controllable component and a stable reference | In [FRB 20220912A](source_phase/README.md) even small rotations of the entire peak were readable. [Vela](isolated_peaks/README.md) supplied stronger narrow components. | The two properties occurred separately. A smaller rotating fraction reduces the angle. A fluctuating angle spoils precise forecasts. |
| Propagation or receiver phase drifts faster than a message | A ratio or phase difference that removes the drift before averaging | [Two OH transitions](polarization_angle/README.md) supported a differential angle. [A narrow line with two flanks](maser_phase_control/README.md) also offers a local reference. | Frequency-local electronics can imitate source changes. Simultaneous independent instruments are important. |
| Timing is easier to alter than intensity | A recurrent clock and a profile stable enough to recognize common shifts | [Her X-1 and Cen X-3](spin_harmonics/README.md) supplied full spin profiles. [Irregular stellar pulsations](stellar_timing/README.md) could absorb a small extra wait with little change to their variability. | Splitting a pulse can reproduce two harmonic phases. Delayed pulses can also be missed, breaking the symbol order. |
| Separate receivers need to recognize the same time interval | A repeatable sequence without a jointly selected list | [Two observatories](paired_pulses/README.md) located 20/20 intact 128-pulse intervals. [A short radio flash](two_sites/README.md) gave a peak but few shared fine features. | A saved reference is needed. A count slip near a frame boundary can be indistinguishable from shifting the entire frame. |
| A fixed supply of pulse amplitudes and a flexible schedule | A known ordering that survives gain changes and ranking errors | A [seven-bit order code](permutation/README.md) preserved all eight intensities per block in a replay. | The emitter must schedule or store pulses. The digital ordering recovered more complete messages than the tent map. |

## Three limits on interpretation

1. **Irregularity cannot identify a generator.** A particular quadratic map has [exactly fair, independent signs](phase_magnitude/README.md) under its invariant law. A finite record of signs has the same likelihood under an ordinary random encoder. Extra analog structure is required even to test the map.
2. **Reading a message and recognizing a rule are separate tasks.** A receiver can recover more than 80% of simulated signs while never recovering a two-step prediction. Conversely a deterministic oscillator without an external message can satisfy a predictive rule.
3. **A controlled injection measures a conditional opportunity.** It does not show that nature supplies the assumed actuator, that an emitter can choose the clock and affected component, or that a transmission has been observed. An unknown instrument effect, ordinary source variability and propagation need independent checks.

## Practical ranking

First seek a repeatable reference in independently measured channels. Then estimate which fraction of the observable can change and how much angle or timing uncertainty remains on the actual symbol timescale. Test known changes through the complete receiver, including acquisition. Compare a periodic encoder, a random process matching the tested short history and an ordinary source or instrument effect. Reserve different observations for confirmation.

Only an improvement over these controls under a stated physical constraint gives an engineering reason to prefer chaos. The [results index](../RESULTS.md) separates observations and simulations. None of the four source classes has supplied a confirmed communication candidate.
