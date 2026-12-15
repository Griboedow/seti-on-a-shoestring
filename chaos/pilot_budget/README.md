# How many clean pulses would pay for calibration?

**Twelve pilots in a 32-event frame gave a useful compromise on both dates.** In the later records of pulsar B1937+21 this left 734 sign decisions with 67.7% correct, versus 278 decisions at 75.2% with 24 pilots. A receiver optimizing accuracy alone would prefer the denser schedule. A receiver valuing more correct than incorrect decisions per observed event gained with 12.

The [previous calibration](../reference_age/README.md) used 24 pulses immediately before eight test pulses. A [pilot-free receiver](../differential_tail/README.md) was less accurate. Here the schedule is different. In each frame we calibrate the receiver for the **next** frame using selected pulses. All other events can carry hypothetical data. Even the current pilots are predictable with the previous template, so we can measure calibration quality on the same set of events under every policy.

## Selection and later check

The [protocol](protocol.md) compares six budgets and three scheduling rules on the previously measured 2,304-event sections per date. We [froze](lock.json) the choice before applying this new comparison to the previously examined 640-event sections. The two samples provide different pulse identities. This is a new receiver benchmark on reused records. The results describe sign decisions on ordinary propagation and ideal simulated reversals. There are no recovered external data.

We selected the regular budget with the largest worse-date score after requiring at least 60% positive tail signs and an eight-point advantage over the pre-pulse comparison window on both dates. The score is correct minus incorrect sign decisions divided by all 32 positions in each evaluated frame. Pilots, overlapping snippets and excluded pulses count as zero. Each date starts with one unscored frame to acquire the template. The score is an engineering choice. It does not measure channel capacity or account for error correction.

| Pilots | Initial worse-date score | Later accuracy MJD 58245 | Later accuracy MJD 58298 | Later worse-date score |
|---:|---:|---:|---:|---:|
| 2 | 0.090 | 57.6% | 56.0% | 0.109 |
| 4 | 0.158 | 55.1% | 60.4% | 0.089 |
| 8 | 0.210 | 63.6% | 67.7% | 0.201 |
| 12 | **0.223** | 67.1% | 68.3% | **0.211** |
| 16 | 0.212 | 66.8% | 71.5% | 0.164 |
| 24 | 0.099 | 76.0% | 74.2% | 0.105 |

The selected 12-pilot schedule retained the two accuracy cuts and beat the 24-pilot net score on each later date. Median frame-mean ages since the last pilot were 12.09 and 8.15 s. Eight pilots came close and did better on the second date. These dates do not establish an optimum for other channels. [Initial summary](initial_summary.csv) · [Later summary](later_summary.csv).

## Should the bright pulses be pilots?

We let the instantaneous prompt power choose a pilot before reading the delayed tail. A running threshold used the previous 32 usable prompts, with a final quota rule. Both parties were assumed to share the same selection, timing and valid-event mask. The transmitter might see a very different pulse amplitude before propagation.

| Later sample at 12 pilots | Gain in accuracy on all events | Gain on remaining data events |
|---|---:|---:|
| MJD 58245 | +6.15 percentage points | +1.34 points |
| MJD 58298 | +6.12 percentage points | +2.78 points |

A stronger reference helped on the common set, but reserving bright pulses also removed them from the data stream. The three-point improvement required on both measurements did not transfer to data events. The minimum score used for selecting k above considered only the regular policy. On the later dates using dim pilots gave 59.6% and 69.2% on data events. Detector noise, scintillation and repeated use of the same observations limit interpretation.

## Replay

The prompt powers and decision masks are reductions of Nikhil Mahajan's [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Run `python verify.py` offline to recompute the choices from [initial](initial_prompts.csv) and [later](later_prompts.csv) prompt powers. The [initial](initial.csv) and [later](later.csv) per-frame tables store bit masks, with the earliest event in the least significant bit. The training mask refers to the preceding frame. Test, reserved, positive and blank masks refer to the current frame. The verifier checks chronology, mask membership, all counts, the [design](plan.json) and the [selection](choice.json).

For full voltage replay first prepare both [earlier](../reference_age/README.md#reproduction) and [later](../differential_tail/README.md#replay) caches including their reduced windows. Use one BLAS thread and run `python replay.py initial later` or `python verify.py --cache`. This also applies simulated whole-tail signs to the measured complex data and checks every output changes with the intended sign.
