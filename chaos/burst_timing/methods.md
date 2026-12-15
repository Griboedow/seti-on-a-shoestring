# Measurements, checks and limits

## What the receiver can see

For successive gaps a and b in seconds, form `r = f (ln b − 2 ln a) − phase` modulo one. A source ready after a random delay can postpone release until r reaches a permitted slot. The controller would act before emission. Delaying a pulse already in flight is outside this model. The law expands small phase errors locally and then wraps them, as in a doubling map. It requires no prediction of the unperturbed gap. Neither a matching law nor a noisy time series would establish chaos in the underlying source.

At f = 24, the maximum postponement is exp(1/24) − 1 ≈ 4.25% of the **current ready time**. For 10 seconds that is at most 425 ms. The two revised choices are one third of a log cell apart, about 140 ms at 10 seconds but only 14 ms at one second. Delays stretch the elapsed train and can push the final pulse outside a session. No emitted energy or energy saving was inferred.

The observed position errors compound. With independent timestamp error σ on three arrivals, first-order propagation gives an rms phase error of `f σ sqrt((2/a)² + (1/b + 2/a)² + (1/b)²)` cycles. This includes the shared middle arrival. For equal 10 s intervals at f = 24 and σ = 10 ms it is about 0.090 cycles. Short intervals are more fragile.

## Primary measurements

The [protocol](protocol.md) defines a signed concentration score S on both half-cycle slots. In training we scanned 3,585 scales and selected one angle and scale per target. The fitted scales were 21.640625 for 20220912A and 54.40625 for 20240114A. Training scores of 0.097 and 0.075 were already smaller than either corresponding fitted alternative. We evaluated their predictions regardless. Raw positions and cuts are in [sessions.csv](sessions.csv). Gaps in neighboring pairs overlap.

| Source and sample | Rows retained | After merging | Pairs | S | Shuffle tail | Cell tail |
|---|---:|---:|---:|---:|---:|---:|
| 20220912A, early FAST (F1) | 472 | 402 | 317 | 0.097 | — | — |
| Later FAST (F2) | 604 | 548 | 447 | 0.051 | 0.014 | 0.030 |
| Nançay (N) | 296 | 275 | 138 | −0.059 | 0.410 | 0.568 |
| 20240114A, Green Bank (G) | 437 | 385 | 313 | 0.075 | — | — |
| Effelsberg, MJD 60439 (E1) | 262 | 246 | 174 | −0.022 | 0.458 | 0.373 |
| Effelsberg, later (E2) | 580 | 519 | 348 | −0.034 | 0.565 | 0.534 |

Neither source approached replicated transfer. Later FAST alone showed a small positive excess, below the required 0.12 and above the 0.005 upper-tail cuts. Its score fell to −0.012 for a 60 s maximum gap. Its other telescope gave a negative score. The [fixed sensitivity checks](checks.csv) also kept close components separate or merged at 30 and 300 ms. No alternative setting met the shape gate. The [control distributions](controls.csv) test local reordering and within-cell scrambling, with 999 draws each. They do not model every possible intrinsic timing process. No global probability of artificial origin follows from the tails.

## Which timestamps entered

[Source URLs and digests](sources.csv) cover three VizieR catalogues and a Zenodo release. Integer nanoseconds are a storage unit. The input observations have much lower precision. Each stored window includes integer MJD, start within that day, event offsets and duplicate counts. Only Nançay provides log-based exposure here. Elsewhere start means first detected event. We split at long gaps and impose a maximum interval, but cannot eliminate every shorter observing interruption.

- [Zhang et al., FAST](https://arxiv.org/abs/2304.14665) and [the catalogue](https://doi.org/10.26093/cds/vizier/ba-xv-4e) give 1,076 entries on 17 dates, with barycentric 1.5 GHz times quantized in 86.4 µs. One repeated timestamp collapses under the merge rule.
- [Konijn et al., Nançay](https://arxiv.org/abs/2407.10155) and their [reproduction package](https://doi.org/10.5281/zenodo.13889738) supply 696 candidate rows. The compact supplementary CSV rounds times to 0.864 s. We reconstruct detection times from the candidate filename's start MJD plus local candidate seconds. These are detection proxies. Each belongs to exactly one of 68 logged scans totaling 60.99 h. We drop 14 scans containing 15 inconsistencies with the rounded supplement and one more scan with six exact duplicates. The remaining 53 scans cover 46.30 h, with detections in 33. Keeping all scans gives S = −0.040 on 354 pairs. Nançay includes earlier epochs than FAST. Its nearest listed event on any shared date is over four hours away from a FAST event.
- [Xie et al., Green Bank](https://doi.org/10.3847/1538-4365/add2eb) and [the catalogue](https://doi.org/10.26093/cds/vizier/bb-8p-1h) provide 437 events in two sessions at 720–920 MHz. The local raw filename `fast24.tsv` is a cache label for this Green Bank table.
- [Limaye et al., Effelsberg](https://arxiv.org/abs/2510.08367) and [the catalogue](https://doi.org/10.26093/cds/vizier/bc-p5/leh) provide 847 entries, including 63 duplicate timestamps. The first five detections predate Green Bank. We use the remaining 842 rows as tabulated and merge close components. Green Bank and Effelsberg MJD ticks are 0.864 ms. The Effelsberg table labels its arrivals topocentric. The preprint discusses different band references and the published catalogue has a different row count. We avoid assuming a common sub-millisecond time reference across bands. Band-dependent delays or missing components can wash out a real timing progression.

We never form a gap across telescopes. A constant shift of all arrival times cancels. A constant scaling of all gaps is absorbed by the fitted offset if unchanged between measurements. Variable dispersion, different frequency selection, unresolved clusters, clock-rate changes and missing bursts matter. The empirical thin-and-jitter controls cannot determine their true rates.

## Why the first test needed revision

All 80 no-payload doubling runs at f = 24 passed at f = 12. Every other original negative control failed. The [algebra](extension.md) shows why the set of possible residues for two antipodal slots is exactly a single finer lattice. Even a strong repeat would be ambiguous. This failure and the original measurements are preserved.

We changed the permitted residues to 0 and 1/3 and reserved 2/3. The revised score T penalizes concentration at the reserved location and the gate allows at most 25% of pairs there. The two primary sources supplied only simulated readiness intervals for the new trials. We bound a [separate decision record](revision.json) before checking the real times of [FRB 121102](https://arxiv.org/abs/2107.08205), previously used for another question in [repeat_frb](../repeat_frb/README.md). It adds no new observations. The chronological groups contain 632, 477 and 543 catalogue rows. Discovery used 303 eligible pairs and selected f = 30.359375. The two later groups gave T = −0.018 and −0.034. The reserved slot held 74/241 and 92/268 pairs. Neither met the depletion or concentration requirement. A nonuniform intrinsic oscillator could also suppress a slot. The revision addresses the demonstrated alias only.

## Sensitivity and reading errors

Each replay shifts a **synthetic** sequence on real observed cadences and relearns the scale, phase and alternatives in discovery. Fits have no true parameter lookup. A recovery below requires passing both validation gates and selecting within 1/64 of the injected scale. The conditions were fixed [for the first search](replay_plan.md) and [for the revision](extension.md). The revision uses new seeds. These are conditional trials on three fixed sets of active periods. Percentages are neither sky completeness nor independent astrophysical samples.

| Trial | 20220912A | 20240114A | 121102 archive |
|---|---:|---:|---:|
| Original, 2 ms rms | 40/40 | 40/40 | — |
| Original, 30 ms rms | 3/40 | 17/40 | — |
| Revised, 2 ms rms | 20/20 | 20/20 | 20/20 |
| Revised, 10 ms rms | 1/20 | 8/20 | 20/20 |
| Revised, 30 ms rms | 0/20 | 0/20 | 16/20 |
| Revised, 20% loss, 2 ms | 20/20 | 20/20 | 18/20 |
| Revised, 50% loss, 2 ms | 0/20 | 1/20 | 3/20 |

The archival discovery median eligible gap was 47.8 s, versus 9.4 and 13.7 s for the primary discoveries. Long waits help at fixed timestamp error. None of the 480 revised negative controls passed, including 60 single-slot experiments. The control grid includes the old binary scheme, a full three-slot lattice, conventional clock timing, memoryless log spacing, fixed log-ratio progression, permuted intervals and correlated stochastic gaps. See the [original](sensitivity.csv) and [revised](revision_sensitivity.csv) tables. A passing scale can be wrong.

[Post-fit symbol accounting](symbols.csv) tracks truth labels in four simulated conditions, across all 20 trials whether or not a signal would have been declared. The first interval initializes each active stretch. Each later transmitted gap counts a bit. The denominator includes symbols the receiver removes through its timing cuts. We count a correct bit only when the observed triplet corresponds to three consecutive emitted pulses and the inferred slot equals the emitted bit. The reserved slot is an erasure. An allowed output spanning missed pulses is unaligned, even when its value matches by chance. We provide no external framing or correction code. At 2 ms without loss, 10,489/11,431 and 9,390/11,837 emitted bits were correctly aligned and recovered on the two new cadences. With 20% lost, those counts fell to 5,415 and 4,766. This is a local recovery diagnostic. It does not reconstruct a continuous message after insertions or deletions.

## Rebuild

Python 3.14.3, NumPy 2.4.4 and Requests 2.32.5 were used. Matplotlib 3.11.2 is optional for the figure. Run from this directory. The offline checks use the compact stored observations and never need `scratch/`. Source reconstruction fetches public tables on a cache miss. The scripts named `train` below regenerate local locks, which have no independent timestamp. The original alias prompted the revision. Rebuilding cannot turn that sequence of decisions into a single prospective test.

```sh
python -B verify.py
python -B catalogue.py
python -B study.py train
python -B study.py validate
python -B replay.py
python -B revision.py train
python -B revision.py validate
python -B new_trials.py
python -B symbols.py
python -B figure.py
python -B verify.py
```
