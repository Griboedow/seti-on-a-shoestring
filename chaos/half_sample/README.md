# Which part of the waveform survives half-sample mixing?

**The old 0/64 result depended on the shape detector.** In the same 64 simulated transmissions, the original pair search recovered 47 coordinates. A score built from third moments retained 46 of those 47, with zero joint passes for 64 copied uniform references. Ordinary asymmetric pulses later fooled the score. It can recognize a feature of this simulated waveform without identifying its generator.

This is a receiver calibration on previously studied Green Bank backgrounds. All transmissions below are artificial additions to reduced intensity. No new sky signal was selected or decoded.

## What changed at the receiver?

In [the original experiment](../shape_plan.md), half-sample mixing means replacing each injected value by its average with the next one before adding it to the measured background. The last sample stays fixed. The same unit-rms waveform loses power in the averaging step. Every receiver below gets exactly the same noisy data.

The original shape gate looked for a strong one-step fold, with a higher score going forward than backward. We also tried undoing the averaging with a regularized linear filter. A third approach uses two samples a and b separated by **two ticks**. The mean of a b (b − a) changes sign under time reversal. It can retain a directional signal even when the one-step fold is weak. We also estimate the pair boundaries from the measured data, average the two copies and apply that diagnostic within each half. No receiver sees the simulated phase.

We used fresh injections on the two pilot fields to set cutoffs and fit a linear classifier to 14 third moments. We froze [its coefficients and input hashes](model.json) before the new injections on six other stars. The [first plan](protocol.md) gives the estimator and prior work. The old pilot case supplied the question, so the exact replay is a retrospective comparison.

## Same waveform, different decisions

All entries count trials. For the original 64 placements the pair gate alone recovered 47. For the 192 new placements on six other stars it recovered 140. The shape-only column gives the second gate the correct tile and lag, including placements missed by the first gate. The combined decision requires both the correct blind recovery and the shape gate in two later visits with their direction controls.

| Receiver | Original, both / 64 | Six other stars, shape / 192 | Six other stars, both / 192 |
|---|---:|---:|---:|
| Original fold at 0.10 | 0 | 0 | 0 |
| Regularized inverse and fold at 0.10 | 0 | 0 | 0 |
| Original fold, fitted cut | 7 | 30 | 26 |
| Regularized inverse and fold, fitted cut | 35 | 125 | 99 |
| Negative skewness | 27 | 87 | 71 |
| Lag-two asymmetry | 41 | 133 | 97 |
| Lag-two asymmetry after averaging the copies | 44 | 172 | 123 |
| Linear score from 14 moments | 46 | 182 | 136 |

At one input rms the linear score passed both gates for zero of 192 copied uniform references, zero of 192 Fourier phase-scrambled references and zero of 192 polarity inversions. It also passed **135 of 192 independent negative exponential and 101 of 192 causal shot-noise references**. Those waveforms were copied, just like the tent reference. The apparent specificity depended strongly on which alternatives we tested. [All counts](test_counts.csv) · [Trial scores](trials.csv)

## Can more realistic controls fix the problem?

After that failure we wrote a [follow-up plan](challenge_plan.md), added asymmetric controls to training on the same two pilot backgrounds and froze a [six-class distance classifier](challenge_model.json). We used new seeds on the same six other stars. The table compares both receivers on those identical new trials, 192 placements per row. The three final waveform types were absent from both training sets.

| Added waveform | Pairs found | Both, original linear score | Both, six-class score |
|---|---:|---:|---:|
| Tent, 1 rms | 137 | 131 | 131 |
| Uniform | 143 | 0 | 0 |
| Fourier phase scramble | 142 | 0 | 0 |
| Inverted tent | 146 | 0 | 0 |
| Negative exponential | 142 | 134 | 0 |
| Short asymmetric pulses | 100 | 99 | 1 |
| Tent, 0.5 rms | 13 | 0 | 0 |
| Tent, 2 rms | 160 | 160 | 1 |
| Reversed tent | 143 | 13 | 0 |
| Negative gamma noise | 144 | 40 | 4 |
| Longer asymmetric pulses | 39 | 38 | 38 |

The new score rejected the trained asymmetric alternatives more often. Changing the pulse decay and event rate defeated it. **38 of 39 paired longer-pulse controls still passed.** The one-rms calibration also rejected almost every double-strength signal. Neither classifier is suitable as a general test for chaos. The loss of the original fold is real, while other features remain measurable under a much narrower interpretation. [Follow-up counts](challenge_counts.csv) · [Trial decisions](challenge_trials.csv)

These placements share observations and comparison scans. No frequency of false matches in the wider sky follows from them. The generator, averaging kernel, amplitude grid and repeat structure are specified by the exercise.

## Replay

Run `python verify.py` here for offline checks on the two models, all count tables, the earlier 128 original waveform comparisons and synthetic score identities. Full replay needs the cached reduced arrays generated by the [pilot](../findings.md) and [extension](../extension/README.md). Their hashes match the [pulse-interval audit](../intervals/README.md). Use the repository environment.

```sh
python receiver.py train
python receiver.py test
python challenge.py train
python challenge.py test
python verify.py
```

[Training decisions](training.csv) · [Training counts](train_counts.csv) · [Receiver code](receiver.py) · [Follow-up code](challenge.py)
