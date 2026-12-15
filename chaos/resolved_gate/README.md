# A direct test of the two halves of each frame

**No stable 12-minute word boundary appeared in MV Lyrae's light.** In TESS sectors 53, 54 and 55 the strongest phases were 19, 15 and 4 out of 36 possible starting positions. Both photometric reductions agreed. The rank for the sector 53 choice was 0.481 after searching all phases, then 0.660 and 0.463 at that same position in later sectors. We required ≤0.01 and the same peak throughout.

The [previous receiver](../word_clock/README.md) saw the total light in each two-minute frame. Here the TESS 20 s samples let us compare two one-minute halves directly. A shutter alternating which half it dims should make the six signed changes agree after flipping every other sign. A new word can reverse all six signs. We kept the [previously selected tick](../word_clock/selection.csv) and preserved all cadence gaps.

![Sector peaks and the effect of shifting a simulated clock away from the spacecraft grid](resolved.png)

## Sensitivity depends on the clock

A direct comparison recovered **24/24** matched full-blocking clocks versus **1/24** after summation. The resolved reader has extra measurements. It can detect attenuation even on a flat source. For partial dimming of the target alone, we allowed for dilution in the aperture and tested one message at each possible start.

| Target dimming | Exact three-sector recovery | Median worst bit accuracy with known start |
|---|---:|---:|
| 0.5% | 0/36 | 62.1% |
| 1% | 33/36 | 73.8% |
| 2% | 36/36 | 89.5% |
| 4% | 36/36 | 99.1% |

The [timing stress](timing.md) found only 5/36 blind passes at 2% dimming when the shutter was delayed by 10 s. A clock running in barycentric time gave 0/36 on the spacecraft-grid receiver. **The 1% result applies only to this aligned injection experiment.** It cannot exclude a clock in another timing system. A deterministic 24-minute pattern passed every trial, so even exact timing would leave the content and origin unresolved.

See the [protocol](protocol.md), [controls and replay](checks.md), [sector scans](measured.csv), [sensitivity](sensitivity.csv) and [decision](decision.json). Run `python verify.py` for offline checks. The TESS mission is funded by the NASA Science Mission Directorate. These observations came from MAST.
