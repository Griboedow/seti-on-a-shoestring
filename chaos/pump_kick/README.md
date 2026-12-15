# Does a pumped oscillator deliver the ideal phase command?

**Every simulated command moved the three-reading statistic in the intended direction. A receiver lacking the undisturbed value still made many errors.** On the full oscillator equations the expected correct fraction was 71.84%, below 85.63% on a passive oscillator with the same frequency detuning. The reduced phase law predicted 98.37%.

[Kuznetsov, Kuznetsov and Sataev](https://doi.org/10.1134/S1063784210120017) study two oscillators at frequencies in the ratio 1 to 2 with periodic pumping at the third harmonic. [Equation 9](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=3) gives a reduced phase rule x′ = −2x − π/2. Their original differential equations approach that behavior approximately. We added an open-loop control and tested whether this approximation is accurate enough for [a receiver with the third reading missing](../kick_reference/negative.md).

## A change in stiffness with no state measurement

Each of four stages lasts four periods of the first oscillator. We read q = arg(x − iẋ/ω) at the end of each pumping stage. Just after the second reading the first oscillator becomes free. During this interval only, we change its natural frequency by ±0.389% without a displacement or velocity jump. This adds 5.575–5.619° of phase in magnitude, strictly below 5.625° for all starting directions. The first-mode radius changes by at most 0.038%. For passive rotation we use the more favorable timing after the first reading.

The receiver decides the sign using R = 2q₀ − 3q₁ + q₃ modulo 2π. This removes the unknown initial phase and linear reference drift in the ideal law. With the full dynamics the uncommanded R has RMS **26.3°**, comparable to the nominal 22.5° response itself. Both signs were tried on each of 16,384 independently initialized simulations. The receiver never sees a second copy without the command.

| Operation | Exact readout | 2.8125° readout noise | 5.625° noise |
|---|---:|---:|---:|
| Full equations, temporary detuning | 78.29% | 71.84% | 69.66% |
| Full equations, ideal input rotation | 78.37% | 71.95% | 69.75% |
| Passive, same temporary detuning | 100% | 85.63% | 70.26% |
| Passive, ideal input | 100% | 85.75% | 70.35% |
| Exact negative doubling | 100% | 98.37% | 85.75% |

Noise is independent Gaussian phase error in each reading. Probabilities integrate over its wrapped distribution. The mean signed displacement relative to the paired uncommanded path was 19.60° with standard deviation 9.93°. Only 33.05% of the displacements fell within 25% of 22.5°. Replacing the detuning with a perfect angle change helped little.

A subsequent amplitude audit found 2,141 starts with a first-mode radius below 0.01 after settling. The primary comparison assigns them the same phase precision as bright runs. A [follow-up](../pump_window/README.md) charges for weak output, varies the pump and losses, and checks continuous transmission. These are simulations. The voltage, noise, time and power budgets of physical hardware remain unmeasured.

## Reproduce

[Protocol and equations](protocol.md) · [Recorded results](results.json) · [GPU run](device.json)

Run `python -B verify.py` with NumPy and SciPy to recompute the scores from [simulated states](states.npz) and compare 32 packets to CPU Runge–Kutta integration. Add `--full` to integrate all four stages with DOP853 on eight starts. Maximum phase differences were 0.000193 rad for the independent adaptive solver and 0.000089 rad in R for the doubled-rate GPU check on 512 starts. They are below the 0.002 rad tolerance.

`python -B generate.py` optionally reruns the ensemble on a double-precision OpenCL GPU with PyOpenCL. The original GTX 1080 run used 732,954,624 RK4 substeps including the refinement test. Each linear stage uses an analytical propagator. Compare short trajectories from identical states because long settling paths can diverge under machine rounding. The [solver digest](solver.json) and [output digest](output_lock.json) preserve the local experiment.
