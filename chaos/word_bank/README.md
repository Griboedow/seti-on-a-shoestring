# Is there a better hidden fifth sign?

**The ordinary product of all four signs was already near the limit of this family.** Of 65,536 possible assignments, 256 prevent exact ambiguity after any single lost reading. Only 32 maximize the minimum distance between remaining angle sequences. The [original parity choice](../word_channel/README.md) is among them. On the measured backgrounds, even choosing the best of 256 separately after seeing each result gained **at most 0.55 percentage points** over parity.

## What was optimized?

For each four-bit word the transmitter can choose either sign for an unobserved fifth iterate of the quadratic map. That choice alters the four emitted magnitudes while preserving the four requested signs. A 16-bit mask with bit j set chooses a positive ending for word j. The [protocol](protocol.md) fixes the ordering and comparisons. A selection made from the two FRB bursts repeats **mask 38505**, the original product rule. Consequently its transfer to Vela has exactly zero gain over parity.

| Measured background | Parity | Best protected assignment on that background | Assignments strictly better than parity | Cyclic digital encoder |
|---|---:|---:|---:|---:|
| FRB 20220912A B1 | 63.10% | 63.17% | 1 | 59.97% |
| FRB 20220912A B2 | 63.22% | 63.46% | 1 | 49.16% |
| Vela A | 42.25% | 42.73% | 7 | 41.29% |
| Vela B | 42.97% | 43.51% | 17 | 45.91% |

These are complete synthetic words recovered with one known missing reading, averaged over its four possible positions. We used the same 86 measured blocks and individual rotating fractions from the [FRB](../word_channel/summary.csv) and [Vela](../isolated_peaks/words.csv) trials. Each block carried all sixteen words in separate replays. The maxima are optimistic upper bounds on these particular records. The table gives no evidence that the stars emitted such words or that a physical chaotic generator is necessary. A digital lookup table can use identical trajectories.

## Why most choices fail

Let a,b,c,d denote the message signs and e the additional sign. The center in the tent coordinate is chosen for the five-sign sequence. When slot one is lost, the remaining angles depend only on b,c,d,e. For a fixed suffix b,c,d the two possible a signs must give different e signs. For each of eight suffixes we may choose either orientation, giving 2⁸ protected rules. Any other single erasure leaves the first angle intact. With exact precision this angle identifies every word.

All protected assignments have the same sixteen possible suffixes in some order. They have the same mean square of 72 square degrees per emitted slot at a 12° scale. After losing slot one, two suffixes with opposite first signs and identical subsequent states are separated by only **2 × 12° × sin(π/32) = 2.3524°**. This upper bound applies to every protected rule. Other erasures can produce closer pairs.

| Worst separation after deleting any one position | Protected assignments |
|---:|---:|
| 0.8327° | 128 |
| 1.7234° | 64 |
| 1.9876° | 32 |
| 2.3524° | 32 |

The [enumeration](protected.csv) uses Euclidean distance across the remaining three angles. Every assignment has just one nearest pair at its worst distance. Of the 32 best, 16 simultaneously attain the largest minimum for **each** deleted position. These include the simpler choice e = abc (mask 49980). Its first angle has a mean of 0.00736° across the sixteen words, versus 0.37545° for e = abcd. Equal mean square allows different constant offsets. The three-sign choice gave 62.28%, 62.74%, 41.89% and 42.85% on the four backgrounds.

## Execution and independent checks

Run `python verify.py` offline to recompute [every total](all.npz) on a CPU, compare with the earlier decoder for six complete assignments including non-protected choices, and check the [selection and transfer](transfer.csv). `python bank.py` performs the CPU search. The [local lock](plan.json) covers the study plan, code and input digests.

The optional [OpenCL kernel](count.cl) needs PyOpenCL and an OpenCL GPU. We used PyOpenCL 2026.1.5 with a GTX 1080. Run `python bank.py --gpu` for that path and `python benchmark.py` for a comparison. The host precomputes the better and tied candidates in double precision. The kernel intersects 32-bit masks, counts remaining ties and awards 720720/k integer units for a k-way tie. Totals fit unsigned 32-bit integers. All 524,288 totals agreed exactly with the CPU calculation.

With the same comparisons ready, five warmed runs gave median counting times of 5.35 ms on that GPU including transfers and 965 ms with the NumPy implementation on a Ryzen 7 2700X. The implementations use different algorithms. Timing excludes compilation, template comparisons, geometry, reading and verification. It measures only the counter in this experiment.

Derived from D. M. Hewitt et al., [FRB 20220912A reproduction package](https://doi.org/10.5281/zenodo.10552561), and Bailes et al., [Parkes P981](https://doi.org/10.25919/5c7eb4c36b45f), both [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We grouped measured linear polarization, modeled partial rotations and compared synthetic word assignments.
