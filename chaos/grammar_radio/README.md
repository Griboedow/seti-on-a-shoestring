# Can a longer history reveal a rule with no known alphabet?

**One pattern survived the first test. It failed the follow-up.** Near 1,542.66 MHz a four-level predictor learned toward HIP 112190 worked on two later visits. On fresh samples it passed only two of three visits to that star. The same predictor passed all three visits to an unrelated star selected for prior interference. This frequency range also showed a strong shared timing signal in every follow-up scan.

## What was unknown?

Suppose a transmitter uses three brightness levels. After any two levels it can send either of two permitted successors. The choice carries one bit. In our simulation the forbidden successor is the sum of the preceding two levels modulo three. If the initial pair is uniform and choices are fair, every adjacent pair remains equally likely. A receiver remembering just the last symbol cannot predict better than chance. Knowing the last two gives a theoretical gain of log₂(3) − 1, about 0.585 bit per symbol without noise.

The [receiver](grammar.py) gets no forbidden-word list, message, map, parity rule or period. It tries 56 combinations of averaging width, alphabet and history length. A weak or absent spectral clock line is allowed. At each scale it aligns the samples to large changes in mean intensity and divides the averages by empirical quantiles into two, three or four levels. A small table counts the possible successors to each history of two to four symbols.

[The plan](protocol.md) fixes the scoring rules. In every test window the baseline knows both the most recent level and how long it has persisted, up to the history depth. It gets to fit the test outcomes. We ask how many bits of predictive log loss the frozen table saves even against that advantage. This deliberately discounts slow changes in brightness. Counts never cross gaps. Rank thresholds and alignment are local to the window. A positive gain measures predictability conditional on that representation.

## Green Bank search

We reused the first target and comparison scans in 28 groups on 20 stars. The later scans contribute [112 sets of four previously unused blocks](manifest.csv), adding 160.35 seconds on target plus equal control time. Each block contains 2,048 samples at 349.53 µs per sample. The [selection](selection.md) covers 32 disjoint frequency tiles, 5.86 MHz each. No raw-data mask or ranking used the new samples to train the model.

We fitted on the first two valid discovery windows and selected on the remaining discovery data. We [froze](lock.json) one [table](models.json) and [forecast](forecast.csv) per available tile before scoring the later data. Acquiring the raw bytes preceded this lock, which has no external timestamp. Of 896 sequence–tile combinations, 824 had discovery fits and 758 had full coverage across all six scans. All 20 stars contributed. The strongest 3-visit minimum margin over the run baseline and comparison was **0.02376 bit per symbol**. The next best was 0.01125, below the 0.02 threshold.

[HIP 112190, tile 1](validation.csv) was the sole survivor. The selected width was one sample with four levels and two preceding symbols. Here are the original gains, in bits per predicted symbol.

| Target visit | Over first order | Over the run baseline | Comparison over its run baseline |
|---|---:|---:|---:|
| Discovery holdout | 0.0676 | 0.0238 | −0.0025 |
| Later 1 | 0.0545 | 0.0354 | 0.0039 |
| Later 2 | 0.0426 | 0.0286 | −0.1983 |

Both later gains exceeded all 19 phase-randomized references and all 19 rearrangements preserving every adjacent-pair count. These are conditional diagnostics. They give no calibrated probability for the full search.

## Does the table belong to that direction?

[Before fetching more samples](recheck_plan.md) we chose the same star and two others with strong power at the [previously seen 4.615 ms frame](../joint_radio/README.md). We kept the HIP 112190 table unchanged and collected [18 more sets of blocks](recheck_manifest.csv), adding 25.77 seconds in each direction class on the same dates and instrument.

| Pointing | Target visits passing the full repeat test | Comment |
|---|---:|---|
| HIP 112190 | 2/3 | The middle visit lost 0.0059 bit per symbol against the run baseline. |
| HIP 31592 | 0/3 | One comparison had only two usable windows. Two paired visits were evaluable. |
| HIP 68469 | 3/3 | All three visits passed with the table from another field. |

[All 18 scans](recheck.csv) had high transition power at 120/26 ms. That frame and band are consistent with [GMR-2 satellite communications](https://www.etsi.org/deliver/etsi_ts/101300_101399/1013770501/01.01.01_60/ts_1013770501v010101p.pdf). In a [descriptive check](profile.csv) all six original scans of HIP 112190 and its comparison directions had their strongest absolute autocorrelation between lags 2 and 48 at lag 13. This is compatible with a shared disturbance. It cannot identify a spacecraft, establish that a specific frame caused the predictive gain or locate an emitter at a star.

## Could ordinary signals pass?

Yes. The [first calibration](recovery.csv) accepted 95 of 96 covered copies of a repeating nine-symbol pattern, 26 persistent first-order chains and seven sequences of independent held levels. At twice the background rms it accepted 83 ternary and 94 four-level transmissions. It found the intended alphabet and width in 82 and 91 of those respectively. At four times the rms it accepted 83 ternary trials but got the nominal parameters in only 66. Incorrect scales can also look predictable.

We made [one revision](revision_plan.md). Require high next-symbol uncertainty given just one symbol, no large short-lag autocorrelation and weak comparison gain. On the existing HIP 112190 data this would reject the case **retrospectively**. Autocorrelations of 0.537 and 0.562 exceeded 0.35. The dedicated new-block check above used the original criteria.

The table compares both receivers on the **same fresh simulated draws** after the revision was fixed. Each row has 112 placements on previously observed backgrounds, 96 usable. Counts are detections of a restriction, irrespective of the selected alphabet. The unit is local rms before integration. Signals were added after masking.

| Added signal | Initial receiver | Revised |
|---|---:|---:|
| Ternary, 0.5 rms | 0 | 0 |
| Ternary, 1 rms | 14 | 14 |
| Ternary, 2 rms | 82 | 80 |
| Ternary, 4 rms | 78 | 78 |
| Four levels, 2 rms | 94 | 94 |
| Ternary, 5% longer off-grid symbols, 2 rms | 36 | 14 |
| Same rule in both directions, 2 rms | 2 | 0 |
| Independent held levels, 2 rms | 4 | 0 |
| Persistent first-order chain, 2 rms | 25 | 0 |
| Oscillating Gaussian process, 2 rms | 2 | 0 |
| Repeating nine-symbol pattern, 2 rms | 96 | 0 |
| Autonomous choices under the same restriction, 2 rms | 83 | 81 |

The [revised counts](revised_counts.csv) show a cost in timing tolerance. Real emissions with persistence or repeated framing could fail too. The final row draws from the exact same conditional law as the first ternary example, with fresh random choices interpreted as internal fluctuations. The two interpretations give identical observable distributions. No score on these data can establish whether the choices represent a message. The simulations do not cover the digitizer, arbitrary source variability, scattering or all terrestrial formats.

## Replay

Use the [project environment](../../requirements.txt). Run `python verify.py` offline to reconcile observations, model choices, gate decisions, paired trials and nonoverlapping times. For full replay run from this directory in the following order.

```sh
python acquire.py
python search.py forecast
python search.py validate
python simulate.py
python recheck_fetch.py
python recheck.py
python profile_cell.py
python revise.py
python verify.py
```

The scripts reuse [public archive intake](../joint_radio/inputs.py) with a separate ignored scratch directory. [Training](training.csv) and [later](later.csv) reductions are checked before simulations. The [initial](trials.csv) and [revised](revised_trials.csv) trials include coverage losses. The [revision lock](revision_lock.json) records the first results and new plan, with the same local-only timing limitation. Exact numerical replay can depend on the library versions.
