# A sign that schedules the next symbol

**One of 124 new pulsars passed the timing test. The follow-up points to a neighboring pulsar.** In the J1643−4505 observation, the secondary pulse shape correlates at 0.986 with a separate observation of J1644−4559. Repeating that profile with constant amplitude and no message reproduces the effect. We found no convincing evidence of an artificial transmission.

## What was the machine looking for?

Imagine two short intervals after a pulsar pulse. Placing more energy in the first interval sends one sign, and placing it in the second sends the other sign. One sign schedules the next symbol two rotations later, the other five rotations later. The same choice carries a bit and tells the receiver when to listen again.

The algorithm knows the pulsar period and the two possible waits. It starts without an event time or sign convention. A five-state countdown sums over all compatible event sequences. The test compares the result in both directions of time. A separate decoder reconstructs the most likely sequence in [synthetic transmissions](recovery/README.md).

The [protocol](protocol.md) and [list of sources](data/sample.csv) were fixed before measuring the new observations. Intervals that depend on the *preceding interval* have been studied in [other observations](../../chaos/intervals/protocol.md). Here the predictor is the **signed difference in two quiet windows**.

## Population and individual results

| Sample | Pulsars | Scored rotations | Sources with p ≤ 0.01 | Expected | Upper binomial p |
|---|---:|---:|---:|---:|---:|
| [New observations](search/scores.csv) | 124 | 69,664 | 1 | 1.24 | 0.712 |
| [Previously inspected observations](search/previous.csv) | 925 | 1,224,356 | 6 | 9.25 | 0.900 |

The [archive checks](data/README.md) accepted all 127 new recordings. Three lacked suitable windows. Each complete block covers 32 rotations and scores the central 28. The previous observations are a separate retrospective check. We did not combine their significance with the new sample.

The formal pass on J1643−4505 had p = 0.00000328, or 0.000407 after accounting for the 124 targets. A similar preference appeared **before the main pulse**, an important warning. [Noise calibration](controls/README.md) also showed that asymmetric interference can produce too many low p-values. The ranks are conditional on the noise assumptions.

## How a regular pulse mimicked a changing interval

![The measured pulse shifts between the two windows. A fit outside the windows predicts their contrast.](search/two-rotations.png)

Two turns of J1643−4505 take 474.78 ms. The second pulse train repeats every 455.07 ms. The difference of 19.71 ms is close enough to the 22.26 ms between window centers that the next pulse can land in the other window. That produces the apparent short-delay response.

- [Pulse shape and timing](instrument/README.md) agree with a much brighter pulsar 0.915° away, observed separately five months later. The frequency-averaged data cannot establish how that signal entered the recording.
- [Prediction from other phase bins](search/README.md) explains 51.9% of the post-pulse contrast variance. The model excluded all four test windows and their margins. After subtracting it, the interval score fell from −4.10 to −0.27. An earlier cross-time estimate had mixed results, documented alongside the masked fit.
- [A periodic replica](replica-plan.md) with the observed geometry and noise level passed the full test in [210 of 512 trials](search/replica.json). This is a source-specific explanation. It is not a survey-wide false-alarm rate.

## An independent telescope

In a [2014 Parkes recording](parkes/README.md) pointed at J1643−4505, its spin ranked first among 65 local frequency windows. The window around the neighbor's spin ranked 61st. Weak pulses could escape this check. Parkes used a different beam and observed five years earlier. This comparison checked the two spin frequencies only.

## Could the receiver synchronize?

At an injected contrast of 1.5 times the measured noise scale, the decoder recovered the exact time and sign of **82.57%** of planted events. Removing the first 128 rotations and restarting gave **82.89%** on the remaining events. The stricter source test passed 117 of 496 messages at that amplitude, versus none of the matched controls with shuffled signs. The [full recovery experiment](recovery/README.md) includes weaker signals and the effects of the contaminated recording.

## Reproduce

From the repository root with the [project environment](../../requirements.txt), run `python pulsekeys/intervals/verify.py`. This offline audit repeats the source scores, exact ranks, masked and cross-time predictions, periodic replicas, the Parkes frequency and sensitivity checks, and all 3,968 message trials. See [MeerKAT acquisition](data/README.md), the [neighbor observation](instrument/README.md) and the [analysis replay](search/README.md) to return to the original archives.
