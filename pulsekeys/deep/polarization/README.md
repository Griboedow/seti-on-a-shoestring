# Paired polarization triples in longer pulsar records

**No source passed the frozen screen.** Across 78 new pulsars the mean agreement of the two triple signs was 50.099% near the pulse and 50.010% in quiet windows. Four sources in each window had unadjusted p < 0.05. The equal-source population gave p = 0.6854 on pulse and 0.4925 off pulse. Omitting each source in turn left the on-pulse population score between −0.837 and −0.192. The individual family and the population each had a threshold of 0.00625.

Of the [80 selected objects](../data/sample.csv), J1913+1011 had 512 phase bins per rotation where 1,024 were required. J1107−5907 had no disjoint 96-bin control window. After retaining complete groups of 128, the [eligible records](exposure.json) contributed 486,016 rotations and 1,610,688 validation frames per window.

## What the test measures

In each frame we take two successive triples of measured polarization vectors (Q, U, V) and compare the signs of their determinants. A common rotation or reflection preserves the agreement. A transmitter could choose the first sign randomly and repeat it once. The receiver would see the relation only if the six slots stayed aligned across rotations.

The [frozen protocol](protocol.md) reuses the [first analysis](../../handedness/protocol.md). Each pulsar provides its own training and validation halves. The early half selects one of 42 grids. The late half tests that grid against exchanging second triples between adjacent rotations and against the five other packet phases. The same choice is applied to a quiet window. The sign randomization uses 32 blocks and 65,535 draws. Intrinsic pulse modes and correlated interference can break the assumption of independent, symmetric block contrasts.

## J1836−1324

The smallest raw p was 0.000504. Bonferroni correction across 78 pulsars raised it to **0.03928**, above the planned threshold. The training half selected four-bin slots (698.2 µs) at offset one bin. Over 3,264 later frames the match rate was 51.317% near the pulse and 50.276% in the control.

The [post hoc stability check](stability.json) keeps the training grid fixed. Each validation block spans 34 rotations. Contrast measures the match advantage over exchanged triples relative to the other five phases. The normalized score is the sum of block contrasts divided by their Euclidean norm.

| Window | Positive / zero / negative blocks | Contrast in quarters 3 and 4 | Mean contrast | Score | Score after dropping any one block |
|---|---:|---:|---:|---:|---:|
| On pulse | 20 / 2 / 10 | +0.03309, +0.03382 | +0.03346 | +3.127 | +2.963 to +3.330 |
| Off pulse | 15 / 1 / 16 | −0.03554, +0.00466 | −0.01544 | −1.044 | −1.369 to −0.692 |

The mean contrast difference was +0.04890. These diagnostics describe an object chosen after examining all 78 results. An independent test would require another observation.

In a [fixed-grid follow-up](../tail/README.md), the 110 rotations left outside the original analysis produced a contrast of −0.00606. This short stretch did not reproduce the positive alignment advantage.

## Sensitivity

For each of the first twelve eligible pulsars in name order, four paired trials used the first 1,024 rotations. We added isotropic polarization vectors in one-bin slots and repeated the full search. The amplitude unit is the median off-pulse vector length in the training half.

| Added length | Linked triples passing | Independent triples passing |
|---:|---:|---:|
| 1 unit | 33/48 | 0/48 |
| 2 units | 48/48 | 0/48 |
| 4 units | 48/48 | 0/48 |

These trials use short measured backgrounds and reuse each background across amplitudes. They measure sensitivity to this specific constraint on Stokes vectors. They omit propagation and the telescope response and give no limit on transmitter power.

## Replay

From this directory, run `python replicate.py verify` with NumPy installed. This checks the sample, windows and grid arithmetic, then recomputes the [per-source results](results.csv), [population statistics](summary.json) and [injection summaries](sensitivity.json) offline. The [integer counts](measurements.npz) have axes for source, window, block, grid and statistic. The [injection arrays](sensitivity.npz) contain the selected grids, held-out contrasts and match rates.

To regenerate the reductions and [paired injections](injected.json), follow the [deep census instructions](../data/README.md) and run `python replicate.py all`. Supply `--cache PATH` if the decoded stacks are outside `../scratch/meer`. The spectra were averaged over frequency in the [MeerKAT data product](https://doi.org/10.5281/zenodo.18980772).
