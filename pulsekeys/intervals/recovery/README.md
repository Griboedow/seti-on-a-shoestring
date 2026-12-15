# Can a receiver recover the events without knowing when they start?

At 1.5 times the measured noise scale the decoder recovered **75,221 of 91,101 inserted events (82.57%)** at the exact rotation and with the correct emitted sign. After discarding the opening 128 rotations and starting from scratch, it recovered 60,466 of 72,948 remaining events (82.89%). Only 117 of the 496 original trials passed the source screen. The decoder always assumes a message and will place events in noise, so decoding accuracy and evidence for a message answer different questions.

![Source passes and exact event recovery on measured backgrounds](recovery.png)

## Detecting the rule

The [frozen plan](../recovery-plan.md) uses 124 [measured backgrounds](../data/README.md) with 79,616 complete rotations per sweep. Each pulsar received four synthetic messages, two in either sign convention. A matched control shuffled the emitted signs once per trial, preserving their counts and every event time. The same events and shuffle were used at all four amplitudes. One amplitude unit is 1.4826 times the median absolute deviation of the original contrast after trimming its incomplete final block.

| Added contrast | Linked p ≤ 0.01 | Linked passes | Shuffled p ≤ 0.01 | Shuffled passes | Convention correct, linked |
|---|---:|---:|---:|---:|---:|
| 0.5× | 7 | 2 | 6 | 3 | 318/496 |
| 1× | 48 | 5 | 8 | 1 | 462/496 |
| 1.5× | 351 | 117 | 6 | 0 | 495/496 |
| 2× | 480 | 342 | 3 | 0 | 496/496 |

Each column covers 496 trials per amplitude. The [source screen](../protocol.md) keeps the 124-source correction, checks the direction in both halves, recomputes the 3/4 timing control after insertion and retains each original pre-pulse control. All four shuffled passes across amplitudes came from J1643−4505. That same background produced both linked passes at 0.5×. Those weak passes offer little evidence for recovery of the inserted rule.

## Decoding the linked trials

| Added contrast | Time precision | Time recall | Time and sign | Time and sign after cut | Sign at supplied times |
|---|---:|---:|---:|---:|---:|
| 0.5× | 36.52% | 34.80% | 24.77% | 24.57% | 68.56% |
| 1× | 65.30% | 62.71% | 54.79% | 53.63% | 82.83% |
| 1.5× | 88.34% | 86.47% | 82.57% | 82.89% | 91.61% |
| 2× | 96.20% | 95.34% | 93.82% | 93.91% | 96.15% |

All trials contribute, including those that failed the screen. Precision divides exact time matches by predicted events. Recall and the time-and-sign fraction use the true event count. The supplied-time benchmark takes the sign of the normalized contrast at the known rotation, with half credit for a tie.

The signed-rank direction selects the sign convention, positive on a tie. A five-state Viterbi decoder estimates the most likely continuous path from the stationary distribution with fixed amplitude 1.5. It retains all 32 positions in each block using the central 28 to estimate location and scale. The decoder gets no true start, event times or sign mapping. After the cut it refits the mapping on the remaining data alone. The tests assume a known rotation period. Reused backgrounds and additive contrasts limit these results to this simulation.

## Replay

Run `python verify.py` here to check 55 short paths by exhaustive enumeration, compare 64 decisions with the survey and replay all 3,968 [trials](trials.csv) and the [summary](summary.json) offline. The `supplied_twice` column gives twice the supplied-time score to retain ties as integers. Cut fields apply only to linked messages. To regenerate the files run `python recover.py` and then `python plot.py`.
