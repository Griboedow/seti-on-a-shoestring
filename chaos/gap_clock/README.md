# One lost reading can reverse the bit decision

**The receiver found the packet clock even when the third reading of every four was removed without a timestamp.** One extra unmarked loss had a different effect. On the full stream, keeping the old clock reduced raw sign accuracy from 98.42% to **14.37%**. The misplaced statistic favors the opposite sign. Rechecking the clock on a separate block restored 98.42%. These are simulations with known oscillator physics and unknown packet timing.

## What the receiver had to find

Every P oscillator returns carry one weak phase command. For each of 64 trials, the receiver searched 135 hypotheses using 1,024 ordered angles. It knew neither the start offset, P in 4–12, nor whether slot 2 had been deleted from every packet. A second block of 1,024 angles allowed one timing correction. The final 1,024 tested the result. The indexed comparison retains blank markers and gets timing directly from them.

| Returns per bit | Full, clean | Compacted, clean | Full, one loss and repair | Compacted, one loss and repair |
|---:|---:|---:|---:|---:|
| 4 | 64/64 | 64/64 | 64/64 | 64/64 |
| 6 | 64/64 | 64/64 | 64/64 | 64/64 |
| 8 | 62/64 | 63/64 | 62/64 | 63/64 |

These counts require correct format, spacing, origin and both phase checks. After the extra loss the frozen clock gave zero correctly timed signs in both blind formats. At P = 4 the compacted stream yielded 50.08% raw accuracy before repair and 98.45% after it. With timestamps preserved an extra blank in the reserved block left the final positions intact. Counting the two earlier blocks as overhead, the repaired ideal streams delivered about **8.18 correct signs per 100 native returns** at P = 4. The detector assumes regular returns and at most one slip between acquisition and evaluation. It cannot infer an absolute duration in seconds.

## What could fool a waiting observer?

* **A slower clock.** Ranking candidates by mean score alone failed in all 256 blind P = 4 and 6 trials. Every second packet is a subset of a valid clock. At least one such subset must equal or beat the full mean. Weighting by the square root of the number of triples favors repeated support. [Timing identities and counts](timing.md)
* **A repeating table.** A fixed eight-entry phase table with no fresh input passed 60/64 full and 61/64 compacted tests at P = 4. The phase contrast cannot establish a message. The specific alternating table predicts sign alternation, so independent future signs can falsify it. Any finite record could still be played from a longer table. A drifting tone passed once in the compacted P = 4 control. Independent phases and unforced doubling never passed the blind test.
* **Timing versus mechanism.** The [selected nonlinear oscillator](../pump_window/README.md) supplied one continuous simulated path of 4,160 returns. With P = 4 all 64 readout-noise and slope draws in each blind format passed cleanly and after repair. Full-stream raw accuracy fell to 14.80% after a slip. The 64 draws share a trajectory. No transmitter, hardware fault or astronomical signal was observed.

[Frozen protocol](protocol.md) · [Clock counts](clocks.csv) · [Symbol and exposure counts](signs.csv) · [Offline checks](timing.md#reproduce)
