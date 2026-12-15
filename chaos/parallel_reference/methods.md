# How a complex reference survives scattering

## Physical interpretation

The [original study by Mahajan & van Kerkwijk](https://doi.org/10.3847/1538-4357/acec3a) shows that the intrinsic giant pulse can approach an impulse on the timescale of interstellar scattering. In a narrow band and one circular polarization, the observed waveform is approximately

```text
x_j(τ) = s_j h(τ,t_j) + receiver noise.
```

The unknown complex number s_j can change at every pulse. The many-path impulse response h looks irregular as a function of delay τ, yet it can remain similar for nearby arrival times t_j. Calibrate two different sections of h on past pulses, then project a new pulse onto those two filters. If both outputs are driven by s_j, their conjugate product approximately cancels its phase. An input that is unpredictable before arrival can supply a reference as soon as the prompt portion is observed. A changing response, multiple excitations or insufficient signal strength can destroy that advantage.

This mechanism is more specific than simply splitting a random waveform into two disjoint pieces. Independent random field samples in the two windows would have no such common complex factor. The data support a shared excitation through a locally repeatable propagation response. We do not resolve individual rays or establish that a broad, continuously changing input would work the same way.

The original study detected giant pulses by matched filtering and inferred the wavefield, including a distinct feature delayed by more than one rotation. Here the [new prediction](design.md) is whether a past calibration and a later prompt can **assign two real tails to the right two prompts** better than intensity can, retaining differential phase. The [earlier scintillation work](../scintillation/methods.md) on this pulsar used a different observation at MJD 53873, with power integrated for 15 s. The present analysis starts from complex electric-field samples.

## Source and acquisition

Derived from Nikhil Mahajan, *PSR B1937+21 Giant Pulse Baseband Data Release*, v1, [Zenodo 7901384](https://doi.org/10.5281/zenodo.7901384), licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The filters, projections, summary tables and plot here are reductions and analyses of that material. The [data paper](https://arxiv.org/abs/2305.13274) describes passband normalization, dispersion correction and relative hand timing. We use the release's MJD labels and measured UTC start times. No absolute phase or sky handedness is assumed.

- The original archive is 45,886,898,265 bytes. We used its final 8,192 bytes and four 12.5 MB ranges at the start of each of four compressed members. The [17 distinct spans](ranges.csv) total 200,008,192 bytes. A smaller file-structure probe lies inside the first span of the pilot member. Local digests check the exact ranges used. We did not verify the full ZIP checksum or decompress full members.
- [read.py](read.py) checks HTTP ranges, ZIP member names, layout, sampling and metadata. It examines the serialized data with `pickletools.genops` to extract numeric buffers and times. It never unpickles objects. Each record contains 12,500 complex samples at 320 ns spacing in each of two circular polarizations, spanning 4 ms. We use the 327 and 352 MHz bands, each 3.125 MHz wide. Their UTC starts agree exactly for every record used.
- We read the first 256 events on MJD 58245 and 58298. Their starts span 168.95 s and 126.46 s respectively. The two bands describe the same 512 pulses. The first 64 at 327 MHz on the first date informed the receiver design. We exclude the first 64 on each date from both calibration and validation. Eight further events participated in pairs less than 4.001 ms apart and were excluded to prevent any overlap, including across boundaries.
- We [assigned](times.csv) 188 pulses to training and 188 to validation. Four successive groups on each date use their own earlier calibration. No event enters more than one group or both roles. Each training interval supplies 22–24 pulses over 8.79–17.03 s. Their [filters](filters.npz) and [time layout](groups.csv) were hashed with the [primary rule](protocol.md) and its code before validation projections. The [local lock](lock.json) checks consistency and has no independent timestamp. The compressed prefixes and record timing metadata were available before the lock.

These are selected, sub-sample-aligned events. The published search used an approximately 0.4 ms reference span on multiple streams, with iterative templates from nearby pulses. It also used a broad observing interval to find the distant feature. Those choices can affect selection and timing even outside the original trigger span. The present holdout applies to the receiver fit and pair measurements, conditional on this public sample. It cannot provide an independent discovery of the event catalogue or of the distant scattering feature.

## Receiver and measured performance

The approximate onset came from the pilot at about 400–420 µs into the released snippets. We fixed a reference origin 400 µs from the start. In each band the leading left singular vector of the calibration prompts estimates their relative complex excitation across both hands. The same vector combines the calibration examples at each delay to form unit-norm matched filters. This keeps the two filters in the same phase convention. We project later pulses onto the frozen filters and form separate coordinates for both hands and both bands. Frequencies are combined through the resulting products. There is no assumption of a common carrier phase between bands.

For two pulses the difference between the total correctly paired and swapped projections is Re[(a₁ − a₂)ᴴ(b₁ − b₂)], for prompt vectors a and tail vectors b. The sign of this difference decides the assignment. Equivalently, choose the pairing with smaller total squared vector distance. Each decision sees two real tails, including their separate noise. Timing labels determine the truth and play no role in the primary matching rule. This is a forced choice between known possibilities. A receiver in operation would still need event identification and calibration.

| Fixed window relative to onset | Field | Total power | Weighted power | Coherent magnitude |
|---|---:|---:|---:|---:|
| 192–352 µs, within published search span | 93 | 59 | 68 | 85 |
| **448–608 µs, primary** | **72** | **40** | **41** | **57** |
| Published distant feature, positive rotation rate | 44 | 45 | 44 | 50 |
| Same distant feature, negative rotation rate | 48 | 45 | 51 | 38 |
| −352 to −192 µs, earlier comparison | 44 | 45 | 43 | 53 |

All entries count correct assignments in 94 [disjoint pairs](pairs.csv). The [primary criteria](protocol.md) passed. Field matching beat the weighted power receiver on 39 pairs and lost to it on eight. The weighted receiver received the benefit of the same high-resolution training filters, using their squared magnitudes as sample weights. The coherent-magnitude receiver used within-window voltage phase but discarded the relative phase between the two projections. These comparisons do not bound every possible intensity-based receiver.

No one of 999 random whole-event phase rotations of the delayed projections equaled the pooled primary field accuracy. They preserve all powers, within-tail relative phases and coherent magnitudes. The add-one fraction was 0.001 pooled, 0.001 on the first date and 0.011 on the second. The [table](pairing.csv) also gives the conditional fair-coin reference. Pairs share calibration, a pulsar and propagation. We make no claim of an independent-trials sky significance.

The far windows span ±80 µs about the reported 2.422 and 2.650 ms features. The two rate forecasts have opposite signs of ν dτ/dt, using the published 4.15 and 4.75 µs/day slopes. There was no free frequency-dependent displacement or fit of a new delay. These windows may include other emission during later pulsar rotations. The short, weak calibration and the many-path phase evolution differ from fitting a full delay-Doppler wavefield over the long original observations. Poor assignment here leaves that reported feature entirely plausible.

## Phase and time coverage

At the near delay, 142 of the 188 single-pulse projections had a positive real cross product. The angle of their complex sum was −3.81°, with normalized modulus 0.329. The two [date-specific angles](phase.csv) were −10.49° and +5.23°. The pooled angle is a weighted aggregate. Individual pulses can have large phase errors. Splitting on prompt strength gave 131/170 positive for the strong subset and 11/18 for the weaker one. In the first half of each forecast by record index the total was 74/92, followed by 68/96 in the second halves.

The [descriptive age check](age.csv) uses the [UTC layouts](layout.csv) to measure elapsed time from the last calibration pulse and from the calibration centroid. Times are differences of snippet starts, which also give the separation of equal-delay samples. In the table below a pair is timed at its later member. Each observation has its own independent template fit. Age bins were added after scoring.

| Seconds since last calibration pulse | Groups contributing pulses | Correct pairs | Positive pulse projections |
|---|---:|---:|---:|
| 0 to <5 | 8 | 21/28 | 49/59 |
| 5 to <10 | 8 | 24/36 | 48/72 |
| 10 to <15 | 7 | 19/21 | 34/42 |
| 15 and later | 3 | 8/9 | 11/15 |

Elapsed time was 0.107–25.443 s, median 6.982 s. From the centroid it was 4.23–34.08 s. The first ten seconds have the broadest repeated coverage, with 45/64 correct assignments. Only the first date contributes beyond 11.83 s. The nonmonotone results and unequal sampling preclude estimating a coherence lifetime from these bins. A lifetime test would need fresh observations with comparable coverage at increasing, fixed ages.

## What else could pass?

The [additional controls](checks.md) follow the primary result. They preserve that decision.

- All eight calibration groups were above half on the primary task. An alternative pairing across each group's halves yielded 69/94. Using 327 or 352 MHz alone gave 70/94 and 60/94. The latter was only 25/47 on the second date. The two subbands sample the same events.
- Keeping each output's angle at unit magnitude yielded 75/94. Using the corresponding calibration from the other date gave 55/94. The originally specified one-event shift yielded 31/94. It mechanically puts one correct partner on the wrong side of every pair. A **two-event shift** avoids this artifact and yielded 51/94.
- A [single best lag](rigid.csv) and phase learned per band in each calibration group yielded 46/94 and 96/188 positive individual products. This check compares the actual prompt and tail samples directly. A single translated field segment is a poor description of these data. Two separately learned sections of the same irregular impulse response perform better.
- In the [ordinary channel simulation](ordinary.csv), an effective gain of 0.10 on a shared random excitation plus independent receiver noise averaged 76.6/94 correct, with 5th–95th percentiles of 71–82 across 256 realizations. A random phase on each tail gave 46.6/94 with identical powers. This illustrative gain was not measured on a physical ray. A static response can account for an apparent phase reference with no communication. Correlated instrumental effects also remain possible.

## Assignment versus sign transmission

The measured association is between real pulse windows. **There are no transmitted labels in the observations.** If the whole recorded delayed window were multiplied by an unknown ±1, a linear matched filter would change sign with it. An in-phase sign decision would be correct exactly where the original projection was positive, here 142/188. Every individual intensity would remain identical. [verify.py](verify.py) checks this algebra with an explicit sign stream. This is a post-recording replay. It rotates even the receiver noise and presupposes separate access to the entire delayed component.

In the separate simulation the switch acts only on the latent delayed source before independent receiver noise. The 0.10 gain example recovers 79.5% of random signs. This does not imply a device could manipulate the observed plasma paths or pay a particular energy cost. It illustrates the potential of a shared, irregular phase reference and its natural alternative.

## Reproduce

From this directory, `python verify.py` checks the hashes, timing exclusions, learning and evaluation roles, all decisions from [compact measurements](observed.npz), two equivalent pairing formulas, phase rotations, controls, timing summaries and simulations. Only NumPy and SciPy are needed. `python verify.py --raw` also recomputes every filter and projection using the cached byte ranges, without network access. The compact measurements contain complex matched-filter outputs and the two intensity summaries. [Control arrays](controls.npz) hold the other-date projections and the direct replica products.

To acquire and replay the public ranges in a working copy, install Requests and use these commands. Matplotlib is required for the figure. Preserve the existing lock and tables for comparison. Numerical library changes can alter floating-point results and byte hashes. The original run used Python 3.14, NumPy 2.4 and SciPy 1.18 with `OPENBLAS_NUM_THREADS=1`. The ignored `scratch/` directory holds only local cache material.

```sh
python fetch.py
python reduction.py train
python reduction.py validate
python compare.py
python checks.py
python age.py
python figure.py
python verify.py --raw
```
