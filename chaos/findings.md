# Does a changing radio envelope arrive in pairs?

**No pilot prediction passed.** Two of six stellar fields had sufficient validation coverage under the quantization-aware rule. Neither had a positive paired-envelope score at the predicted frequency and lag. The original, stricter mask left too few comparison cells in every field. The [separate multiplanet sample](extension/README.md) uses the same detector on new pointings.

## What survives in these data

Imagine sending a different snippet of a fluctuating waveform with every bit. Send each snippet twice, reversing the sign of the second copy for one bit value. A receiver that retains the electric field can compare signs. A power detector squares away that information. If the **power itself varies slowly enough**, it can still record two similar envelopes, followed by two similar but different ones. A constant-envelope modulation or a fast signal averaged within each exposure could be invisible here.

The [test plan and closest searches](protocol.md) define two requirements. The lagged match must alternate at the symbol clock and exceed nearby delays. It must also be positive and stronger than a full-symbol repeat. We take the smaller margin. A negative score fails at least one of these requirements. We select a frequency group and delay on the first target and comparison of each sequence, then evaluate the same coordinates on separate visits. Unknown phase is allowed. No further tuning uses those visits.

## The actual observing conditions

We matched the [84 original pointings](archive.csv) to the [high-time product](https://doi.org/10.1088/1538-3873/ab3e82) in the Green Bank archive. Each scan contributes four separated windows of 2,048 samples, **2.863 s per scan**, for a total of 120.259 s on target and the same time off target. We used 32 groups of 16 channels from 1,363.95 to 1,551.45 MHz. A group spans 5.859375 MHz. The possible half-symbol lengths were 2.796, 5.592, 11.185 and 22.370 ms, corresponding to about 179, 89, 45 and 22 symbols per second. These are four receiver settings, not measured transmission rates. [Dispersion budgets](geometry/README.md) quantify the allowed frequency-dependent delays.

Eight-bit quantization made many channels look constant by a median-deviation measure. The [revised mask](quantization.md) was fixed after examining discovery samples and before any validation scoring. The original mask retained 66,755 of 172,032 channel-windows. The second retained 169,987. A channel can vary and still contain interference. Requiring usable data on every paired visit and at least 120 of 128 frequency/lag combinations in validation costs coverage, especially for targets with many dates. The [initial coverage](discovery.csv) and [later coverage](validation_coverage.csv) include both versions.

| Target | Dates | Predicted centre (MHz) | Half-symbol (ms) | Target beats control | Usable validation cells | Decision |
|---|---:|---:|---:|---:|---:|---|
| HIP 114622 | 8 | 1530.945 | 22.370 | 7/16 | 112 | Insufficient coverage |
| HIP 13402 | 2 | 1378.601 | 22.370 | 1/4 | 112 | Insufficient coverage |
| HIP 118212 | 1 | 1530.945 | 22.370 | 2/2 | 128 | Failed |
| HIP 62207 | 1 | 1378.601 | 11.185 | 2/2 | 128 | Failed |
| HIP 54677 | 1 | 1448.914 | 11.185 | 2/2 | 104 | Insufficient coverage |
| HIP 56802 | 1 | 1437.195 | 11.185 | 0/2 | 116 | Insufficient coverage |

These are the [quantization-aware forecasts](forecasts.csv) and [later decisions](validation.csv). On HIP 118212 the predicted contrast ranked **first of 128** on separate visits. Yet the target score ranked **last of 128**. Both [target scores](held_out_scores.csv) were negative (−0.038, −0.069). The comparisons were even lower (−0.090, −0.107). A search using only the contrast could have promoted a frequency with no positive evidence for the proposed signal. At HIP 62207 the target ranked 98th and the contrast 17th. Temporal interference, instrumental effects and ordinary modulation remain alternatives to any match. The ranks are descriptive.

## How much signal would the search need?

We added a varying, copied intensity pattern to each target window in one frequency group, one group at a time. Amplitude is the root-mean-square variation relative to the measured group fluctuations. We added the signal after channel masking and averaging, before the final normalization. This bypasses digitization, propagation, receiver filtering and the underlying electric-field statistics. It cannot be converted to a transmitter power. Each trial reruns selection over all 128 cells and checks the original decision rules at the winning coordinates.

| Injected pattern | Recovered / 192 attempted | Recovered / 64 eligible |
|---|---:|---:|
| Tent map, 0.25 rms | 0 | 0 |
| Tent map, 0.5 rms | 36 | 36 |
| Tent map, 1 rms | 59 | 59 |
| Tent map, 2 rms | 59 | 59 |
| Clock 1% slower, 1 rms | 22 | 22 |
| Copied independent noise, 1 rms | 59 | 59 |
| Unpaired noise, 1 rms | 0 | 0 |
| Same paired mechanism in both directions, 1 rms | 0 | 0 |

The two denominators distinguish coverage from signal strength. The five eligible misses at 1 rms all selected the correct coordinates but failed validation. The fixed comparison veto can suppress even a very strong target. The pilot has only two qualifying fields. Repeated trials share real noise and masked channels. See [all injections](injections.csv) and [per-star totals](sensitivity.csv). At 0.5 rms HIP 62207 allowed 29 of 32 recoveries, HIP 118212 only 7 of 32.

## Can we tell copied chaos from copied noise?

Pairing alone did equally well for both at 1 rms. We then designed a [separate simulation](shape_plan.md) using the known one-step tent law of our reference. For a centred tent orbit, a value near zero tends to precede a large positive deviation. A large absolute value tends to precede a negative deviation. We require this dependence to be stronger forward in time than backward and to recur in both later target scans, with weak controls.

![Recovery of paired signals and their tent-map shape at two strengths and two sampling phases](recovery.png)

In the [64 eligible trials per setting](shape_trials.csv), the additional test retained all 59 recovered unit-rms tent signals and none of the 59 recovered copied-noise signals. When each exposure mixed equal parts of adjacent samples, 47 paired patterns remained detectable, but **zero** passed the shape test. This offset is only 175 µs. Averaging also reduces the measured amplitude. The test is specific to the model, clock and sample alignment. It cannot establish deterministic chaos from a short time series. Even a perfect tent map can run without conveying information.

## Reproduce

Use the [project environment](../requirements.txt) in this directory. The offline checks use the saved tables. The main replay needs the archive or the local range cache.

```sh
python -m unittest -v test_pairs
python geometry/limits.py
python collect.py
python survey.py discover
python survey.py validate
python inject.py
python shape.py
python figure.py
```

[archive.py](archive.py) optionally rebuilds the file list from the earlier pointing tables and public index. Use the saved list for exact replay. The 84 source files total about 69.5 GB. Fixed range reads used about 183 MB here. The [manifest](manifest.csv) stores provider identifiers and SHA-256 digests of the local arrays. The [discovery record](lock.json) covers the forecast, code, plans and sample manifest. It is an internal reproducibility check. The observations were already public and the record has no independent timestamp.
