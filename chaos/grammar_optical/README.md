# Can an unknown code be learned from starlight?

**Only Beta Pictoris repeated a longer-memory rule across three visits. Its known pulsations can produce the same result.** No repeating word alignment survived. The receiver can find certain simulated codes in real photometry. A positive result alone says very little about the origin of the light.

![Three Beta Pictoris visits lose the margin after subtracting known pulsations. Six visits to WASP-18 lose it after removing predicted transits.](starlight.png)

The upper panel shows the first four hours of TESS sector 87. The lower panels apply two different fixed tables. The full 54-mode subtraction and the WASP-18 check are exploratory. [Figure code](figure.py) · [Light curve excerpt](beta_trace.csv) · [Pulsation fits](additional_modes.csv) · [Transit shifts](wasp.csv)

## Looking for a rule without specifying its alphabet

A transmitter could choose between two allowed successors after each pair of three-level symbols. With a suitable restriction the nine pairs occur equally often, even though nine of 27 possible triples never occur. A receiver can learn these probabilities without knowing how the source generates its choices. Such a restriction also arises in autonomous systems. The mathematical derivation and exact counting example live in `Griboedow/chaos-attractor-lab`, `docs/frontier-grammar.md`.

The [protocol](protocol.md) compares a probability table learned in visit A with a simpler model fitted directly to the evaluation data. We try two to four brightness levels, two or three past symbols, four fixed time grids and an estimated clock. **Memory** measures improvement over using one past symbol. **Frame** asks whether one consistent position in a word gives additional improvement over unframed memory. **Weak pairs** adds a limit on predictability from a single symbol. A score of 0.025 bit per prediction is required in both stellar products after deducting positive sky gain. See [model.py](model.py) and [weak.py](weak.py).

The first half of A trains candidate tables and the second half selects one per track. We refit that table on all A, then test it on B and C without revising it. Clock estimation can use the whole visit, as can evaluation ranks and phase alignment. These are batch scores. A is a selection score and is optimistic. Corrected and raw aperture flux share photons.

## Three visits to new systems

We obtained [546 light curves for 182 new hosts](../grammar_visits/README.md) within 100 pc. Median A–C separation was 1,827 days. None of the 182 stars occurred in the earlier panel. Of 33 hosts within 20 pc, 31 had three usable visits in each track. Of 16 systems selected for a planet with radius up to 2.5 Earth radii and irradiation 0.25–2 times Earth's, 13 had three usable visits per track. These are catalogue proxies. The measurements combine unresolved light.

| Track | Usable A / B / C | Above cut A / B / C | Usable in all three | Passed A and B | Passed all |
|---|---:|---:|---:|---:|---:|
| Memory | 172 / 170 / 171 | 6 / 2 / 2 | 170 | 1 | 1 |
| Frame | 172 / 171 / 171 | 3 / 0 / 0 | 171 | 0 | 0 |
| Weak pairs | 170 / 168 / 169 | 2 / 0 / 1 | 168 | 0 | 0 |

Single-visit counts include all usable predictions even if A failed. Ten stars lacked A coverage. Two additional stars had no sufficiently weak pairs in A, a rejection under the revised rule. Later measurements require an A model. No B or C outcome was used to replace a target, choose a new table or alter a forecast.

* **Proxima Centauri** passed the initial memory selection at 0.028 bit. The two later scores were −0.015 and −0.017. It also missed both subsequent weak-pair checks. GJ 887, GJ 876 and HD 219134 had three usable visits and no repeating rule.
* **HIP 67851** passed the memory threshold in A and C but scored 0.018 in B. It failed the three-visit prediction.
* **Beta Pictoris** passed the memory threshold at 0.907, 0.920 and 0.861. The separate weak-pair table missed the B limit narrowly, at 0.0422 bit against 0.04. A small change to this exploratory cut would have admitted it. The physical checks below are more informative.

[Initial A](nearby_A.csv) · [B](nearby_B.csv) · [C](nearby_C.csv) · [Weak pairs A](nearby_weak_A.csv) · [B](nearby_weak_B.csv) · [C](nearby_weak_C.csv)

## A prediction for Beta Pictoris

The learned table uses six-minute averages, four levels and two previous symbols. Both [B](nearby_B_controls.csv) and [C](nearby_C_controls.csv) beat all 199 controls preserving adjacent transition counts and all 99 approximate spectrum controls. The latter preserve short-piece spectra imperfectly. Neither family tests the full stellar alternative.

After inspecting the early spectra we [recorded a prediction](beta_plan.md) before acquiring sector 87. The first 12 frequencies in [Zieba et al., Table B.1](https://wrap.warwick.ac.uk/id/eprint/117683/7/WRAP-transiting-exocomet-detected-broadband-Pictoris-system-Kennedy-2019.pdf#page=8) were fixed. We fitted their amplitudes and phases separately in each aperture and visit. The paper's data overlap A. Only C was held back for this prediction. See also the [published stellar variability analysis](https://www.nature.com/articles/s41598-022-09021-2).

| Sector | Corrected variance explained by 12 modes | Measured margin | Model only | After 12 modes | After 54 modes |
|---|---:|---:|---:|---:|---:|
| 4 | 79.7% | 0.943 | 1.004 | 0.264 | −0.628 |
| 34 | 93.8% | 0.920 | 0.959 | 0.210 | −0.605 |
| 87 | 85.1% | 0.861 | 0.932 | 0.493 | −0.534 |

Here sector 4 is scored on its full training record. In sector 87 all [99 independent phase draws](beta_synthetic.csv) with published relative amplitudes and no fitted stellar flux crossed the margin threshold. The [four shifted fits](beta.csv) left margins of 0.861–0.873, compared with 0.493 after removing the actual frequencies. All predictions for C succeeded. Subtraction of 12 modes still left a crossing.

In an [additional check](followup_plan.md) after viewing C, fitting all 54 tabulated frequencies explained 95.5% of its corrected variance and eliminated the crossing in every sector. Subtracting a slower waveform with four harmonics barely moved the score. The full fit uses many parameters and could remove other signals. The [simulation](beta.py) already shows that ordinary pulsations suffice to trigger the rule.

## Why the receiver changed

On [775 earlier targets](../joint_optical/README.md), 26 of 679 usable pairs passed memory and none of 675 passed framing. [Seventeen](old_B_controls.csv) beat both surrogate families. Fourteen of those lost the crossing after [subtracting a periodic component](periods.md). WASP-19, WASP-18 and KELT-14 lost it under [transit masking](../grammar_transits/README.md). These are separate sensitivity tests. The strongest old peak matched the known rotation period of TIC 31381302. [A selections](old_A.csv) · [B results](old_B.csv)

In the [first 24 host pairs](injection_plan.md) at a nominal 1% half span, the memory receiver accepted 23 independent held-level sequences, 17 persistent sequences and all 24 smooth waves. A single level can occupy several exposures. Even independent choices then have predictable boundaries. The discrete trials also have a small within-level chaotic perturbation. Only 9 of 24 planted ternary rules yielded the intended clock, alphabet and history. The frame receiver recovered 20 of 24 intended settings for each alphabet and accepted none of the ordinary controls. [First trial results](injections.csv)

The [revision](revision.md) favors a shorter history in close cases and requires weak one-step prediction. It was fixed after examining the development results and nearby A, before scoring nearby B. The next 32 host pairs were disjoint from the initial 24. Entries show accepted trials followed by correct settings. Each cell has 32 attempts, including coverage failures. The tests identify a family of restrictions, without decoding the chosen symbols as a message.

| Added signal | Half span | Memory | Weak pairs | Frame |
|---|---:|---:|---:|---:|
| Three-level memory | 0.3% | 20 / 8 | 19 / 16 | 0 / 0 |
| Three-level memory | 1% | 31 / 20 | 28 / 26 | 0 / 0 |
| Four-level memory | 0.3% | 16 / 8 | 15 / 13 | 0 / 0 |
| Four-level memory | 1% | 30 / 18 | 28 / 20 | 0 / 0 |
| Three-level frames | 1% | 29 / 0 | 27 / 0 | 28 / 28 |
| Four-level frames | 1% | 28 / 0 | 23 / 0 | 26 / 25 |

The [second trials](retest.csv) reduced independent held-level passes from 26 to zero and persistent passes from 27 to zero. Smooth waves still passed 16 times. Changed rules failed the weak-pair and frame tests. Both memory approaches can respond to frames without identifying their alignment.

### Rejecting concentrated spectra

After seeing all nearby visits we [specified one more simulation](spectrum_plan.md) on 32 different host pairs. Discard a weak-pair detection if four Fourier bins contain over 45% of corrected symbol power in either visit. Use the existing winner without a second selection. The [paired results](spectrum.csv) preserve the earlier sky decisions.

| Signal | Attempts | Weak pairs | With spectral cut | Correct settings retained |
|---|---:|---:|---:|---:|
| Ternary memory at 0.3% and 1% | 64 | 48 | 48 | 46 of 46 |
| Four-level memory at 0.3% and 1% | 64 | 46 | 46 | 36 of 36 |
| Smooth wave | 32 | 11 | 2 | — |
| Twelve stellar modes | 32 | 27 | 1 | — |
| Untouched photometry | 32 | 1 | 1 | — |

The new cut rejected 35 of 38 accepted oscillatory controls and kept all 82 correct recoveries **out of 128 injected memory trials**. Each host was used at multiple amplitudes. Repetition within a host and shared synthetic assumptions preclude treating these as independent population estimates. The cut may discard real spectrally concentrated carriers.

### An untouched star that still passed

The survivor in the third untouched set was **WASP-18**. Its new three-level weak-pair table differs from the original four-level memory table. We [froze the follow-up](followup_plan.md) and tested it in all six existing sectors, including the two used in the trial. All six full scores exceeded the margin cut, and five also passed the full controls. Masking the predicted transit windows made all six margins negative. Seven of nine displaced masks retained a positive crossing in each sector. [All 66 scores](wasp.csv) · [Published orbital phase curve](https://arxiv.org/abs/1811.06020)

## Can a receiver read the bits?

Yes, with a known convention and appreciable losses. In a [retrospective decoding test](payload_plan.md) we replayed the 128 memory injections from the third benchmark. Only the simulator knows the true stream. Each permitted successor represents a bit. The [receiver](payload.py) estimates the B timing and levels, subtracts the two-symbol rule modulo the alphabet size and treats any result other than zero or one as unreadable. Grading aligns the initial index once. It never repairs later timing slips. This assumes a cooperating receiver knows the rule and has a start marker.

| Alphabet | Half span | Correct settings | Right bits | Wrong bits | Error among decisions | Right bits / all sent |
|---|---:|---:|---:|---:|---:|---:|
| Three | 0.3% | 19/32 | 36,363 | 2,670 | 6.84% | 39.57% |
| Three | 1% | 27/32 | 51,788 | 1,443 | 2.71% | 56.35% |
| Four | 0.3% | 12/32 | 18,711 | 2,969 | 13.69% | 20.36% |
| Four | 1% | 24/32 | 42,768 | 1,719 | 3.86% | 46.54% |

Each row covers 91,903 transmitted binary choices over the same visit spans. [The counts](payload.csv) charge every missed acquisition, wrong setting, gap, discarded chunk boundary and invalid symbol against delivery. A mismatched acquisition counts as a lost packet even if a real receiver would fail to notice the mismatch. No error correction was used. The ternary version delivered more correct bits in this experiment. This is a test of a constrained alphabet with a small chaotic perturbation. It leaves open whether chaos itself helps compared with a conventional code. No stellar message was read.

## Did the chaos help?

**We found no delivery advantage for the chaotic perturbation.** The [paired test](ablation_plan.md) keeps the code, bits, timing, gaps and measured energy fixed. It replaces only the small within-level skew-tent trajectory. Each alternative gets the entire blind acquisition procedure. The [original arm](ablation.csv) reproduced every archived payload count.

| Within-level component | Correct acquisitions out of 128 | Correct bits out of 367,612 | Correct delivery | Errors among decisions |
|---|---:|---:|---:|---:|
| Skew tent | 82 | 149,630 | 40.70% | 5.56% |
| Same samples shuffled | 82 | 154,441 | 42.01% | 5.22% |
| None | 84 | 152,300 | 41.43% | 5.68% |

| Correct delivery by condition | Skew tent | Shuffled | None |
|---|---:|---:|---:|
| Three levels, 0.3% | 39.57% | 39.50% | 39.60% |
| Three levels, 1% | 56.35% | 58.77% | 56.38% |
| Four levels, 0.3% | 20.36% | 20.41% | 20.13% |
| Four levels, 1% | 46.54% | 49.37% | 49.60% |

Removing the perturbation lost one acquisition and gained three. Shuffling lost four and gained four. The observed delivery differences relative to the original were +0.73 and +1.31 percentage points respectively. An exploratory [paired bootstrap](verify.py) resampled the 32 host backgrounds with replacement 20,000 times, preserving all four cases per host. The central 95% ranges of the pooled differences were −1.18 to +2.77 points and −1.61 to +4.41 points. The signs are uncertain. This is a sensitivity check on a small, selected set of backgrounds. It cannot establish equivalence.

The [implementation](ablation.py) matches the sum of squared injected intensities over retained exposures independently in each visit. That is an observation-space proxy for energy. The discrete transition restriction stays intact in every variant. These results concern a specific intensity receiver that never synchronizes to the fine chaotic trajectory. They leave open other uses of chaos, including systems that explicitly track its dynamics.

## Interpretation and replay

For this form of optical data, stable word alignment is the more selective signature in our tested controls. A broad-spectrum restriction with weak one-step dependence warrants a transit check, a stellar frequency check and an independent follow-up. Neither approach identifies deterministic chaos. A stochastic source with the same conditional probabilities has exactly the same observed law. The injections enter archived photometry after extraction. They give no transmitter-power limits. Clocks outside the tested grids, very weak signals, unbalanced alphabets, varying rules and phase-only transmissions can all escape detection. Surrogate ranks are conditional diagnostics without a survey-wide false-alarm calibration.

Run `python verify.py` offline in the [project environment](../../requirements.txt). It checks eight local locks, visit ordering, predictions, control ranks, 1,216 simulated or untouched visit pairs, three variants of 128 embedded payload trials and the stellar diagnostics. Locks are local records without external timestamps. Replaying full photometry requires the [old inputs](../joint_optical/README.md) and [new visits](../grammar_visits/README.md). In a separate checkout with the same numerical libraries, run the following from this directory. The provided manifests and frozen predictions are sufficient for later stages. Recomputing model files requires byte-identical numerical output to satisfy the original locks.

```sh
python run_search.py old A
python run_search.py old B
python controls.py old B
python challenge.py
python ../grammar_visits/fetch.py A B
python run_search.py nearby A
python weak.py A
python retest.py
python run_search.py nearby B
python weak.py B
python controls.py nearby B
python checkpoint.py
python ../grammar_visits/fetch.py C
python run_search.py nearby C
python weak.py C
python controls.py nearby C
python beta.py
python ../grammar_transits/diagnose.py
python periods.py run
python spectrum.py
python followup.py
python payload.py
python ablation.py
python figure.py
python verify.py
```
