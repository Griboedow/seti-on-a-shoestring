# Can two receivers recover the same pulse count from irregular light?

**A stored 128-pulse reference found all 20 test frames at the other station.** Choosing the position of the brightest pulse in each group of eight required no gain calibration or jointly chosen rejection list. Three ordinary median bits worked equally well for finding intact frames. The peak positions had a modest advantage after a simulated dropped pulse. None of these results demonstrates chaos or intentional transmission.

![Fixed words across two radio telescopes, the effect of an offset, frame retrieval and the effect of a missing rotation](timing.png)

## Two stations and one source

A [later independent reduction of the Parkes powers](../parkes_count/README.md) checks the plotted pulse order, the limitations of background subtraction and the use of spin phase.

[Dawson et al.](https://arxiv.org/abs/2201.05763) measured PSR J0953+0755 at Parkes and FAST. We [digitized 3,900 paired amplitudes](survey.md) from their vector plots. The authors had already aligned the pulses. All 56 jointly flagged outliers remain in our main analysis. A second figure confirms the rendering order by the sign of 3,878 of 3,900 calibration residuals. The plots contain neither voltages nor reliable individual timestamps.

Using each site's first 1,300 pulses for calibration, we evaluated two more sections of 1,300 each. The two sites kept every full eight-pulse group without exchanging a list. A three-bit symbol came from the position of the largest pulse. In a separate comparison the first, fourth and seventh amplitudes gave one bit each by exceeding a local median. Only the latter method used the calibration values.

| Decision | Section B | Section C |
|---|---:|---:|
| Same position of the brightest pulse | 154/162 | 155/162 |
| Same three median bits | 160/162 | 156/162 |
| Same median bit on every individual pulse | 1,288/1,300 | 1,286/1,300 |

Both three-bit methods met the [fixed repeatability targets](protocol.md) in both sections. The position method failed to beat the median by three percentage points. At least 308 of its 309 agreements are stable to half a display step of perturbation per amplitude. Each of the 161 nonzero circular word shifts gave fewer matches. [Scores](scores.csv) · [One-pulse offsets and joint selection](controls.csv)

A sender adding a public reference symbol modulo eight and a receiver subtracting the other station's symbol would recover exactly 309/324 arbitrary three-bit words with the peak method. This assumes a perfect path for the sum, over which plain transmission would be error-free. The useful application here is identifying an interval of a shared observation without an accurate absolute time stamp. No shared secret or extra channel capacity follows.

## Finding an interval

We stored a Parkes reference and looked for the corresponding FAST frame. The closest match had to beat the runner-up by at least three words. When given 20 possible grid positions, both methods accepted 38/40 true 64-pulse frames. Allowing [every possible integer start](recovery.md) gave the following results.

| Reference | Possible starts per search | Peak positions | Median bits |
|---|---:|---:|---:|
| 64 pulses, 24 bits | 1,237 | 29/40 | 28/40 |
| 128 pulses, 48 bits | 1,173 | 20/20 | 20/20 |
| 128 pulses with pulse 33 removed, no repair | 1,172 | 0/20 | 0/20 |

No wrong start passed for intact frames. Searching a different section also gave no accepted starts. Without gap repair the median comparison accepted two wrong starts on shortened frames. A direct start index would take only 11 bits given a common origin. The 48-bit reference presupposes a stored template or a separate channel to deliver it. [Search counts](recovery.csv)

## One missing pulse

For each of those same 20 long frames we removed one pulse from FAST at every possible position in turn. We told the receiver a deletion occurred. It tried [each possible damaged word](deletion.md), ignored it and shifted subsequent words by one pulse. We required an exact starting index and kept the runner-up margin.

| Simulated deletion position | Peak positions | Median bits |
|---|---:|---:|
| Middle half | 1,273/1,280 | 1,214/1,280 |
| Outer quarters combined | 479/1,280 | 390/1,280 |
| First or last eight, included above | 16/320 | 16/320 |
| All positions | 1,752/2,560 | 1,604/2,560 |

The remaining cases were refusals. Neither method accepted a wrong start or any different-section control in the gap-aware replay. Close to either edge, moving the whole frame by one makes nearly the same prediction. For the position reader, only 387 of the 1,752 accepted matches uniquely localized the correct damaged word. Knowing a start rarely suffices to reconstruct the missing pulse. [Summary](deletion.csv) · [Every loss position](positions.csv)

These are deterministic edits of a single published observation. There are 20 templates, not thousands of independent sky records. Band differences, scintillation and interference can all affect agreement.

## Reproduction

Run `python verify.py` offline to check the [aggregate confusion tables and frame distances](counts.npz), every reported decision from stored errors, and a synthetic single-deletion oracle. The source figures and individual amplitudes remain in ignored local storage. Run `python extract.py --fetch` then `python verify.py --raw` to re-extract the original plots and replay all measured outcomes. The [source note](survey.md) gives licensing and accuracy limits. Run `python figure.py` for the plot.

Optionally use `python verify.py --raw --gpu` with PyOpenCL and an OpenCL GPU. On a GeForce GTX 1080 the [kernel](rephase.cl) tried all damaged words at each start. The CPU [updates one term at a time](deletion.py). All 12,011,520 distances and sets of tied minimizing words agreed. Local digests preserve the [initial test](words_lock.json), [integer-start search](recovery_lock.json) and [loss experiment](deletion_lock.json).
