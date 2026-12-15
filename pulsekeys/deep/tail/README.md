# Did the timing preference survive another 110 rotations?

**The preferred phase lost its advantage.** The [main polarization test](../polarization/README.md) had picked out J1836−1324, although it fell short of the discovery threshold. The test only used complete groups of 128 rotations. This left 110 rotations at the end of the observation that had never entered the polarization statistic.

After ranking the sources we [fixed the tail check](protocol.md) before measuring those final polarization vectors. We retained the original 698.2 µs slots, offset and windows. This provided 330 frames per window over about 19.7 seconds of rotation time.

| Window | Raw matches | Previous validation contrast | Tail contrast | Upper sign rank |
|---|---:|---:|---:|---:|
| Around the pulse | 170 / 330 | +0.03346 | −0.00606 | 1,161 / 2,048 |
| Quiet window | 156 / 330 | −0.01544 | −0.01576 | 1,313 / 2,048 |

The on-pulse match rate stayed above half. Once we compared the selected phase to the other five phases and exchanged the second triples between adjacent rotations, the contrast turned slightly negative. The predicted combination failed. This short interval shares the same telescope, epoch and processing as the original data. It has limited power and cannot serve as a new independent observation.

Run `python check.py` here to recompute the [exact block ranks](summary.json) from [the two Stokes windows](windows.npz). The code checks the determinant signs by a second calculation using cross products. To extract the two windows again from the [decoded archive](../data/README.md), run `python check.py --cache ../scratch/meer`.
