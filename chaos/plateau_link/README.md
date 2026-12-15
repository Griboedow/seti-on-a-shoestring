# How long does the frequency stay steady?

**At 48 packets on one stable clock a passive phase step already beats an upper bound for decoding the specified negative doubler.** Both systems have one ±5.625° input per four ticks, no pilot and the third reading missing from every packet. The earlier [single-packet result](../kick_reference/README.md) favored the doubler by 12.63 percentage points. The clock's stability changes the answer.

![Passive pooling across packets and the bound for a negative doubler](train.png)

A passive command remains visible until the next command. The first read of the next packet still measures the previous phase level. Within each level, differences reveal drift without knowing the sign. Fit one common slope, remove it and measure the step between neighboring levels. This uses all the original timestamps. The first and last steps have fewer measurements and count in the score.

For the doubler, an arbitrarily small shift in the unknown initial phase can compensate for the opposite input at a later command. Under a continuous uniform initial phase, the paired histories have the same prior weight. Their entire future agrees. Even a decoder told which pair to choose from has bounded accuracy. The [proof](proof.md) treats measurement noise, wraps and endpoints explicitly.

| Packets with a common clock | Passive mean from linear fit | Passive simulation | Local doubler simulation |
|---:|---:|---:|---:|
| 1 | 85.75% | 85.72% | 98.37% |
| 8 | 96.70% | 96.65% | 98.39% |
| 32 | 98.72% | 98.71% | 98.38% |
| 64 | 99.01% | 99.01% | 98.43% |
| 256 | 99.22% | 99.23% | 98.35% |

The bound for **any decoder of the specified doubler** is 98.91557%. The constructive passive guarantee reaches 98.91695% at 48 and remains above it through 4,096 packets. The gap is initially too small to resolve by the simulations. An earlier crossover with a better passive receiver remains possible. Each [simulation row](scores.json) uses 262,144 signs, independent Gaussian read errors of 2.8125° RMS and the same bits and errors across designs.

When the reference phase and slope changed independently every packet, the pooled passive method fell to 49.88% on 64-packet trains. Reverting to the single-packet passive receiver gave 85.83%, while the local doubler retained 98.37%. The clock change is deliberately abrupt. We have no upper bound for every passive design under that disturbance.

The useful engineering question is how much history shares a predictable phase reference and how long a receiver can wait. These are off-line estimates. The result requires the [specified maps and priors](protocol.md). It says nothing universal about feedback, constrained coding, known oscillator seeds, power or channel capacity.

Run `python -B verify.py` with NumPy to check the pinned files, exact rational trajectories, bounds, wrapped least-squares estimator and simulated counts. `python -B trains.py` prints the complete train comparison. `python -B figure.py` redraws the plot with Matplotlib.
