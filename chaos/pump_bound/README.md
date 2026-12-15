# What does it cost to keep the phase amplifier running?

**Two known damping intervals alone imply a large supply cost.** For the [selected simulated design](../pump_window/README.md), the lower bound on mean positive work during slots 0 through 3 exceeded 1,206 times the upper bound for a regular oscillator with the same initial total energy and the same detuning. This covers the full operating process during those three returns. It does **not** measure the extra work of writing one sign into an already running device.

We used the [archived states](../pump_window/packets.npz) at slots 0, 1 and 3. No new trajectories were integrated. The regular reference stores all starting energy in a single lossless mode and pays for its positive stiffness jump without reclaiming negative work. Neither model supplies energy to a load. The comparison fixes the actuator and starting energy. The two designs have different readout accuracy.

| Design and command | Pumped floor | Regular ceiling | Ratio of means | Stressed ratio | Starts above 100× |
|---|---:|---:|---:|---:|---:|
| Selected + | 8.41738 | 0.006975 | 1,206.78 | 1,142.77 | 8,192 / 8,192 |
| Selected − | 8.41706 | 0.006978 | 1,206.14 | 1,142.17 | 8,192 / 8,192 |
| Original + | 4.03845 | 0.026097 | 154.75 | 146.68 | 7,114 / 8,192 |
| Original − | 4.03959 | 0.026199 | 154.19 | 146.15 | 7,114 / 8,192 |

Entries are rounded. Work is divided by ω²/2 in the unit-mass model. The stress check allows independent ±1% errors in mode radii and arbitrary phases at the archived endpoints. The counts stayed the same. Both selected signs met the [prediction](protocol.md) of a 100× gap on average and for ≥95% of starts. The original design missed the latter criterion. All starts count, including failed reads.

## What the bound includes

At pump switch-off use the bare harmonic energy H = (ẋ² + ω²x² + ẏ² + 4ω²y²)/2. Multiplying the [published equations](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=2) by the actual velocities gives, in unscaled units,

    ΔH = Wpump + Wswitch + Wcommand − D
    Wpump    = −3ωκ ∫I xy cos(3ωt) dt
    Wswitch  = ε [x²y]out−in, III
    Wcommand = (ω′²−ω²)(x_in²−x_out²)/2, II
    D        = β ∫I (ẋ⁴+ẏ⁴) dt + α ∫II ẏ² dt + α ∫IV ẋ² dt.

Sum all stages in the interval. The pump sine vanishes at its boundaries. Stage III conserves H − εx²y internally, so switching its coupling can still cost or return work. Each known stage II loss follows from the second-mode energy before and after its exact linear decay. Adding the first two losses to H₃ − H₀ gives a lower bound on signed external work. Clipping this at zero gives a lower bound on total positive work. The calculation drops the missing slot's loss and all losses in stages I and IV.

**With no command**, the selected floor was already 8.41709. The actual positive stiffness jumps in the two commanded branches averaged 0.001461 and 0.001462. Their signed means were 0.00000257 and 0.00000184. These terms isolate the immediate actuator work. Later pump and coupling work can change, so subtracting the floors cannot determine incremental cost.

Preparation, the fourth return between packets, clock and driver losses, readout and radiated power lie outside this comparison. [Measured optical frequency division](https://doi.org/10.1103/PhysRevA.67.013808) shows that the two mixing processes can coexist in a regular locked device. It provides no watt calibration for the simulated switching cycle.

## Reproduce

Run `python -B verify.py` with NumPy and SciPy. It checks the [frozen inputs](plan.json), [results](results.json) and [digests](result_lock.json), then recomputes the bounds in physical velocity coordinates with independent matrix exponentials. `python -B bound.py` prints the full table using NumPy alone. Both commands work offline.
