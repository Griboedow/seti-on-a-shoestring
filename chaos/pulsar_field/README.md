# Does a pulsar also provide a stable radio phase?

**Power returned at the spin clock. The same coherent field increment did not.** In the corrected gate on B1642−03, 78 of 96 rotations had positive on-minus-off power by the median-channel statistic. The mean excess was **0.60%** of off-gate power. A narrow component selected on the first 32 rotations failed both subsequent phase predictions. This measures a receiver-relative electric field in one observation, with no phase connection to the neutron star's surface.

![Two disjoint folds locate an earlier pulse, individual power differences cluster above zero, and the phase forecast fails](phase.png)

## Why the first window was wrong

The [Dwingeloo archive](https://data.camras.nl/pulsars/) includes complex signed 8-bit voltages sampled at 20 MHz. We used the 8 January 2023 B1642−03 recording by Clubdag, [CAMRAS](https://www.camras.nl/), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [initial test](protocol.md) fixed the pulse gate from the first 16 rotations. Its [peak](pilot.json) was 5.08 robust scales, only 1.45 in the upper half-band, and a reversed dispersion sweep gave a higher peak elsewhere. Blocks A–C gave inconsistent power excess. Even the strongest phase-coherent component on A had coherence 0.998 in the gate and 0.995 half a rotation away. It cannot be assigned to the pulsar.

We kept this miss and specified a [diagnostic check](confirmation.md) on two untouched groups of 32 rotations, clipping individual power outliers before folding. Their [peaks](gate_check.csv) arrived **15.82 and 16.03 ms earlier**, outside the 13.11 ms window. All four half-band peaks agreed to within 1.1 ms of their average. The [second trial](second.md) used the corrected longitude 0.282566 and three more untouched blocks. Both trials and the diagnostic folds are from one 300-second recording. They use 464 disjoint byte ranges totaling 2,527,145,356 bytes. They do not constitute separate telescope visits.

## What was predicted

For each frequency we placed a complex time window along the expected cold-plasma delay and another half a rotation away. We retained 207,360 fine bins with spacing 76.29 Hz. The phase increment is the argument of a complex coefficient times the conjugate of its previous value, one rotation earlier. Correcting sub-sample start rounding allows a stationary receiver tone to advance by a constant angle. We measure the mean cosine of the error relative to a single angle learned on D. An unrelated phase would have expectation zero.

Of 792 power-qualified bins on D we [selected one](second_forecast.json) at 432.097672 MHz by the difference in on and off coherence. The strongest unconditional coherence at 442.377136 MHz was also present between pulses. The table reports the selected bin and the independent broadband power statistic. For power use the mean over rotations of the within-rotation median channel difference, with each channel normalized by its block's average off power.

| Block | Positive differences | Broadband excess | Selected bin on/off | Predicted cosine | Off coherence |
|---|---:|---:|---:|---:|---:|
| [D, fit](D_phase.csv) | 28/32 | +0.72% | 2.07 | 0.381 | 0.022 |
| [E, check](E_phase.csv) | 24/32 | +0.54% | 1.00 | 0.007 | 0.120 |
| [F, check](F_phase.csv) | 26/32 | +0.55% | 0.84 | 0.125 | 0.067 |
| Required in each block | | | ≥2 | ≥0.50 | <0.35 |

The selected bin missed the phase criterion even on D. The two later blocks also lost its power contrast. Amplitude-modulated noise naturally produces a clock in power without reproducing the voltage. This search does not cover rapid drift, arbitrary broadband codes or an absolute emitted phase.

## Sensitivity

[Additions to real coefficients](sensitivity.csv) gave **0, 1, 60 and 60 recoveries out of 64** at field amplitudes 0.5, 1, 2 and 4 times the discovery off-gate RMS of the parent channel. Each trial added one component and competed against the strongest unchanged eligible bin with the original coarse-channel mask. Four strong trials failed the off-gate veto. Changing the advance, randomizing the phases or placing the same component in both gates yielded zero recoveries each. These are bin-centered tests with the correct pulse window. Weak, drifting and poorly aligned components are less constrained.

## Replay

Run `python verify.py` for the compact offline audit, including range disjointness and phase recomputation from the retained complex coefficients. The local [pilot](pilot_lock.json), [A](A_lock.json) and [D](D_lock.json) hashes have no external timestamp. Rebuild from the archive with these commands, in order, from this directory.

```sh
python acquire.py
python pilot.py
python field.py A B C
python confirm.py
python second.py D E F
python inject.py
python figure.py
python verify.py --raw
```
