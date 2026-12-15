# A periodic signal that looks like a variable clock

The [frozen search](../protocol.md) flagged J1643−4505. The same timing preference appeared in two quiet windows before the main pulse. A subsequent analysis found a train consistent with neighboring pulsar J1644−4559. **Repeating the neighbor's observed profile with no encoded message can reproduce the flag.** The following checks were motivated by the flagged source. Their numerical ranks describe the effect and do not establish new discoveries.

![Motion between quiet windows and agreement with the model fitted outside the windows](two-rotations.png)

## What the original test found

A positive early-minus-late difference predicts a gap of two rotations, a negative difference five, or vice versa. A five-state countdown [model](model.py) starts at a random point in the renewal process and averages over all event histories. It compares both sign conventions in forward and reversed time. The direction of the resulting score tells us which convention was preferred.

For J1643−4505, 22 of 26 blocks preferred the convention with the **short interval following a negative sign**. Both halves did so in aggregate. The exact signed-rank p was 0.00000328, or 0.000407 after accounting for the 124 new sources. This number depends on an assumption of symmetric, independent block scores. The [noise checks](../controls/README.md) show how it can fail.

| Test on this recording | Signed score z | Unadjusted p |
|---|---:|---:|
| Main test, 2 or 5 rotations | −4.102 | 0.00000328 |
| Timing control, 3 or 4 rotations | −0.317 | 0.764 |
| Physical control, two earlier quiet windows | −3.873 | 0.0000191 |
| Main test after subtracting the mean of adjacent samples | −3.289 | 0.000525 |

The primary threshold required the absolute score to exceed both controls. It narrowly exceeded the physical control. That control remained strongly structured, so the pass alone gives little evidence of a transmitted code.

## Why two rotations?

The measured target period is about 237.392 ms. Two target rotations take 474.784 ms. The second train has a period of about 455.070 ms. Its next pulse therefore falls **19.71 ms earlier** within the target's phase coordinate two turns later. The centers of the windows are 22.26 ms apart and each window is 7.42 ms wide. A pulse centered in the late window can thus arrive inside the early one two rotations later.

This motion predicts an excess of negative-to-positive transitions. The measured contrast has lag-two correlation −0.170 and lag-five correlation +0.017. Subtracting the periodic model reduces the lag-two correlation to −0.007. The detector can respond to the short-delay component even when the two branches of the proposed rule are not both present.

## Can one set of windows predict another?

The [first diagnostic](../followup.md) fitted harmonics to the pre-pulse contrast in one half of the record and predicted the post-pulse contrast in the other half. The [two correlations](prediction.json) were 0.120 and 0.700. Joined across halves, the correlation was 0.391, but residual variance rose by 10.8%. This fit did not establish a reliable waveform on its own.

The [second diagnostic](../masked-plan.md) removed all four measurement windows and 16 bins on each side before fitting a periodic profile. Only 610 of 1,024 bins per rotation remained. The model learned one frequency, 2.197462 Hz, and one waveform with 32 harmonics. It predicted the withheld contrasts without fitting their amplitudes or phase offsets. The source and frequency region were already known.

| Excluded windows | Prediction r | Variance removed | Original z | Residual z | Residual p |
|---|---:|---:|---:|---:|---:|
| Before main pulse | 0.733 | 53.6% | −3.873 | −0.038 | 0.980 |
| After main pulse | 0.721 | 51.9% | −4.102 | −0.267 | 0.803 |

A half-cycle displacement reduced the two correlations to 0.012 and 0.021. That wrong-phase subtraction also weakened the interval statistic, while increasing the post-pulse variance by 43.3%. **Loss of the score by itself is insufficient.** The correctly timed waveform also predicts the excluded measurements and reduces their variance in both halves. See the [fit summary](masked.json), [per-rotation predictions](masked.csv) and [independent profile comparison](../instrument/README.md).

## Can a periodic neighbor trigger the whole test?

The [replica experiment](../replica-plan.md) repeats the mean profile from a separate 460-rotation observation of J1644−4559. It has no varying message, random waiting time or sign instruction. With 512 random starting phases and Gaussian contrast noise scaled to the observed residuals, 483 replicas gave p ≤ 0.01, 272 passed the corrected p threshold and **210 passed the full screen**, including the other windows and both halves. The median lag-two correlation was −0.210. These frequencies are conditional on this source's profile, window geometry and noise level. See the [trials](replica.csv) and [summary](replica.json).

## Audit and replay

Run `python verify.py` from this directory. The [independent implementation](independent.py) sums future paths backward and counts signed ranks by splitting the assignment space into two parts. It checks all primary likelihoods and ranks, all control likelihoods, the candidate predictions and all periodic replicas. The frozen [design study](design.json) used artificial data only.

For a replay from the reduced inputs run `python survey.py`, `python predict.py`, `python masked.py`, `python replica.py` and `python figure.py`. To regenerate the [masked input](masked-input.npz) and [neighbor profile](neighbor-mean.npy), follow the [data](../data/README.md) and [comparison](../instrument/README.md) instructions, then run `python masked.py --cache ../scratch/meer` and `python replica.py --cache ../scratch/instrument`.
