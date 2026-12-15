# Four pulses as a shared key on longer recordings

**Neither receiver found a qualifying signal.** The original population result of [p = 0.0742](../../response/README.md) did not repeat on new sources. It gave p = 0.9024 here. The alternative receiver gave p = 0.9356. Both one-sided statistics were negative, even when removing any one source or masking large responses.

## What changed

The [protocol](protocol.md) fixes a key from the directions of two changes in pulse energy. If the two changes have the same sign, use +1. If they differ, use −1. A sender might choose one of two quiet time windows after the fourth pulse according to that key. Inverting the choice for eight consecutive quartets would encode a different bit. The test asks whether the signed contrasts agree within these 32-rotation blocks.

* The original receiver chooses an alignment on the first half, then compares sums from odd and even quartets on the two remaining quarters. This covers 16 pairs per block.
* The second receiver trains on the first third. It compares all 28 distinct pairs per block on the next two thirds. Its statistic removes the squared contribution from each individual response, so a lone large response contributes no agreement on its own.

The [catalog](../data/catalog.csv) supplied 79 validated profiles. J1107−5907 had no suitable baseline before the pulse. J1850−0026 lacked a valid pair of later windows. The remaining 77 pulsars yielded 485,826 rotations spanning 26.01 hours before trimming and splitting. The [four gate means](windows.npz) retain their original order. See [gate boundaries and exclusions](gates.csv).

| Held-out measurement | Original | All pairs |
|---|---:|---:|
| Rotations used for fit and validation before alignment margins | 480,640 | 482,208 |
| Rotations in complete validation frames | 235,392 | 316,544 |
| Strongest individual result | J1947+1957 | J0455−6951 |
| Raw p | 0.00369 | 0.03623 |
| Individual p after correcting for 77 tests | 0.2841 | 1.0000 |
| Population statistic | −1.300 | −1.531 |
| Population p | 0.90244 | 0.93558 |
| One-rotation-early control p | 0.97724 | 0.52050 |
| Statistic after masking extreme responses | −1.430 | −1.268 |
| Threshold for each family | 0.0125 | 0.00625 |

For each [source](scores.csv), the observed sum of validation scores is ranked against every pair of cyclic shifts within the two validation sections. One shared alignment is fixed in training. Each source contributes equal weight after scaling by its own shifts. Correlated interference, scintillation and pulse modes can violate the assumptions of these shifts. A large one-sided p here does not establish a negative code.

## How much does a longer record help?

![Comparison of individual recovery with longer records and with disagreements about the key](recovery.png)

We compared the first 1,024 rotations with the full recording of the **same 77 pulsars**. In each [paired trial](injections.csv) both receivers saw the same synthetic message and recorded background. The planted contrast is measured against a robust local noise scale from the original receiver's clean training data. Each receiver then retrains with the added signal present.

| Half-scale signal | First 1,024 rotations | Full recording |
|---|---:|---:|
| Original, individual screen | 10 / 616 | 306 / 616 |
| All pairs, individual screen | 111 / 616 | 548 / 616 |
| Original, 4 of 77 pulsars affected | 112 / 2,000 | 711 / 2,000 |
| All pairs, 4 of 77 pulsars affected | 304 / 2,000 | 1,776 / 2,000 |

In the full records, both receivers passed 302 of the same half-scale trials. Another 246 passed only with all pairs and four passed only with the original. Neither receiver triggered on an unrelated key in any individual trial. This comparison changes the score, training fraction and threshold together. It cannot attribute all the improvement to the additional pairs.

The population rows resample injected trials for the affected sources and draw independent shifts for the others. Some unrelated controls on short records crossed the threshold more often than its nominal rate. For example, 51 of 2,000 original-receiver populations with 15 unrelated half-scale insertions passed (2.55% versus 1.25%). For the full all-pairs records the corresponding counts were 10 of 2,000 at 15 sources and 11 of 2,000 at four. See [all settings and controls](summary.json).

## Can two observers agree on the key?

A [supplementary simulation](mismatch-plan.md) randomly flips the sender's quartet sign while keeping the receiver's measurements and timing fixed. At an error probability of 12.5%, the full all-pairs recovery fell from 548 to 274 of 616 half-scale trials. At 25% it fell to 65, and at 50% it reached zero. The [per-source counts](key-errors.csv) and [totals](key-errors.json) assume independent errors. Real observers could disagree about timing, pulse shape and the key in more complicated ways. The trials reuse eight messages per background and give no limit on transmitter power or occurrence.

## Replay

Run `python verify.py` from this directory. The offline checks compare all 191 earlier scores with the accelerated cosine, recompute both alignments and validation statistics directly on the new sample, and enumerate every shift pair independently for all 20 new records of at most 2,560 rotations. The main implementation accelerates the shift calculation by cross-correlating products at the seven nonzero quartet lags, plus the zero lag for normalization.

Run `python verify.py --full` for all 9,856 injection scores and the population simulations, then `python key_errors.py` for the supplementary trials. To rebuild from the [decoded archive](../data/README.md), run `python reduce.py`, `python study.py`, `python key_errors.py --write` and `python figure.py` in order.
