# Did the 2.684-second repeat persist in W3(OH)?

**No.** Two earlier stretches of the 1665 MHz maser recording happened to favor the same delay. In nine unused stretches the two frequency sets gave mean correlations of **+0.006 and −0.024** at that delay. A fixed pattern learned from the earlier pair also failed to predict the new measurements.

![Original W3 lag scans both peak at 60. The two measured lag correlations in each of nine held-out files vary around zero.](sixty.png)

The [first search](../repeat_sky/README.md) chose 127 slots in A. B and C both chose 60, or 2.68435456 s, after scanning 113 delays. Neither peak was strong compared with the maximum from a full scan on shuffled data. With eight-slot blocks, the [upper ranks](old_scores.csv) were 0.243 for B and 0.814 for C. At lag 60 alone, C also fell below the required 0.10 correlation in one frequency set.

## Was the coincidence unusual?

In 9,999 [reorderings](coincidence.csv), **270** had some pair among A, B and C sharing a winning delay. Of those, 115 matched or exceeded both original peak heights. With twenty-slot blocks the corresponding counts were 273 and 96. Allowing any shared delay to reach the weaker peak in two stretches, even when it did not win both scans, gave upper ranks of 0.070 and 0.055. These comparisons address different ways of noticing the coincidence. They cannot account for every target or pattern that drew attention after the original search.

## Does the pattern keep time?

The [held-out test](heldout.csv) preserves the exact sample count through every gap in the Green Bank scan. We measured four cycles in each of nine new files, totaling **96.64 s on W3**, plus matching durations on HIP9480. All nine W3 intervals passed the [line quality checks](quality.csv). Each set's 60-slot profile from B and C predicted the other set's profile in the new files with correlations of +0.009 and +0.036. Shifting each new interval's clock independently gave an upper rank of 0.224. Even between B and C alone, 26 of the 60 possible shifts did at least as well as the actual alignment. None of the three controls passed both checks.

| Change applied to measured data | Lag passed | Clock passed | Both passed |
|---|---:|---:|---:|
| Repeated phase shifts of ±3° | 0/24 | 24/24 | 0/24 |
| Repeated phase shifts of ±15° | 24/24 | 24/24 | 24/24 |
| Same ±15° word with a new start in every file | 24/24 | 0/24 | 0/24 |
| Independent ±15° signs | 0/24 | 0/24 | 0/24 |

The [injections](trials.csv) illustrate what the two checks can separate. They leave weak signals, intermittent patterns and other clocks unresolved. A selective phase shift inside the receiver can exactly imitate one introduced at the source. These are disjoint sections of the **same observation**, with no independent site or date.

[Prediction](protocol.md) · [Data and checks](methods.md) · [Individual visits](visits.csv) · [Offline verifier](verify.py)
