# Two threshold decisions lose information before the receiver can compare them

**For a real 191-bit laser transmission, the published analog difference gave 12 errors. Any fixed rule combining the two published single-channel bits makes at least 75 errors.** This is an exact bound on that particular digitization. Even giving the two-bit rule the answers to every sample cannot close the gap.

[Spitz et al. (2021)](https://doi.org/10.1038/s41467-021-23527-9) coupled two mid-infrared lasers and transmitted a repeated digital command. The laboratory demonstration is theirs. We [extracted the plotted decisions](sources.md) and tested a new [question about the order of measurement](fusion.md). How much of the benefit could be reproduced if only two independent binary readings remained? The original optical fields are unavailable here.

![Comparing the analog difference with the exact two-bit error floor](fusion.png)

## Where the errors come from

For each of the four observed pairs, count the true commands. A fixed decision must miss at least the minority count in that row. The same calculation gives the exact answer even if the two individual errors are dependent. Exhaustive evaluation of all 16 Boolean maps agrees.

| Two published bits, Figure 3b | True zero | True one | Unavoidable errors |
|---|---:|---:|---:|
| 00 | 52 | 22 | 22 |
| 01 | 18 | 27 | 18 |
| 10 | 2 | 0 | 0 |
| 11 | 35 | 35 | 35 |
| **Total** | **107** | **84** | **75** |

For example, the joint reading 11 is exactly as likely to accompany one command as the other in this record. The original measurements had different amplitudes and timing before thresholding. At least 65 of the 191 published difference decisions cannot be matched by any one instantaneous map, even without requiring those decisions to be correct.

| Panel | Cells | Minimum pair errors | Difference errors | Best balanced accuracy from pair | Difference balanced accuracy |
|---|---:|---:|---:|---:|---:|
| 2b, synchronization | 791 | 144 | 56 | 78.2% | 85.3% |
| 3b, anti-synchronization | 191 | 75 | 12 | 62.1% | 93.0% |
| 2h, reported mismatch | 191 | 32 | 52 | 83.5% | 76.7% |
| 2d, shorter extract | 191 | 43 | 18 | 78.2% | 80.3% |
| 2f, shorter extract | 191 | 40 | 9 | 83.2% | 93.0% |

Both primary panels passed the five-point gain in overall and balanced accuracy. Overall accuracy favors the more common command. Balanced accuracy counts each command class equally and the best local map can differ between criteria. The mismatch row showed the predicted reversal. The [extraction audit](sources.md) also finds discrepancies across panels, especially in the mismatch inputs. We cannot verify exactly how its analog signals were paired. The original command in 2b has 176 plotted ones, versus 174 suggested by the text. All 15 printed error totals agree with the extracted decisions.

## What more information buys

Allowing two neighboring pairs on either side of the current pair gives a ten-bit context. In 3b even a lookup trained on all 187 interior cells still needs 26 errors, versus 12 for the published difference on those cells. In 2b the full-record table needs 67 errors versus 56. This weaker bound is optimistic. Of 351 observed contexts in 2b, 197 occurred once. When trained on the earlier half only, 136 of the 392 later contexts were unseen. The five-pair decision then made 85 errors, versus 21 for the difference.

**Both commands repeat.** Given the first 50 true bits of 2b or the first 100 of 3b and the known period, a clocked lookup reproduces all 741 or 91 later bits respectively. No radio or optical data are needed for that replay. These demonstrations cannot measure secrecy, information rate for arbitrary new messages, or a lower bound for all quantizers. Our [short analog analysis](../qcl_light/README.md) also shows that simply minimizing residual variance can remove useful signal.

For astronomical work the practical implication is to retain matched samples, gain information and timing where possible. One needs a reason the two channels carry a common reference **and** different responses to the intervention. A pair of independently thresholded catalogs may have already lost that distinction.

## Replay

Run `python verify.py` for the [digitization](sources.md) and `python check_fusion.py` for the exact comparison. These work offline. The latter rebuilds the [counts](fusion_counts.csv), [bounds](fusion_bounds.csv), [held-out tables](fusion_transfer.csv) and [period controls](fusion_clocks.csv) using the [pinned analysis](fusion_lock.json). `python figure.py` regenerates the chart. The numeric adaptations of the cited paper retain [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
