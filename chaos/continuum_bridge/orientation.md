# Independent time check of the rotation sign

The [main result](checks.json) failed the assigned sign at JB. The listed opposite sign fit to within 20° at both later times. This motivates an additional instrumental check on **earlier**, unused directions in the same track. We have inspected row metadata and flags only for these times. This test cannot reverse the original decision.

The [nominal circular-hand relation](https://www.aips.nrao.edu/CookHTML/CookBookap10.html) associates RL with Q + iU. A rotating feed and exchanging the circular-hand assignment have opposite effects on the observed phase sign. The [earlier interstation check](../maser_gap/orientation.md) compared one archived column to a proxy made with the same hand labels. Its sign relative to that proxy does not supply an absolute sky convention. A different offset between the two receptors, leakage or a changing source contribution can also produce a large phase error.

Use the same station order, frequency selection, grouping, polar and null pilots and calculation as in the [original protocol](protocol.md). Apply the frozen correction back in time with no further adjustment. The [earlier observations](https://archive.jive.nl/exp/EA035C_060607/pipe/ea035c_1.SCAN) have seven telescopes, without station 4. Use these 1-based inclusive IDI1 rows on 7 June 2006.

| Source | First UTC | Last UTC | Rows |
|---|---|---|---|
| 3C286 | 19:18:59.125 | 19:23:11.125 | 6665–8456 |
| OQ208 | 19:30:59.125 | 19:35:11.125 | 11173–12964 |

Use positions 0,1,3 in the same four-tick grouping, hence at most 48 samples per source and site. Require ≥45 valid samples of each and the mean target magnitude to exceed or equal five times the comparison RMS at **each** site. Predict a relative phase change of +2Δχ at JB (about −78°) and zero at WB, within 20° at each. Require a miss beyond 20° at JB for the earlier nominal −2Δχ rule. Report geometric errors even if amplitude or coverage fails. A sign check counts only if it passes all those requirements. Do not run any additional packet search or use this comparison to tune any correction.
