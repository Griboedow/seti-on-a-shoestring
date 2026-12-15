# Looking for hidden order and a short prediction horizon

**No stable restriction on four-point orderings survived.** Three active stars had a slight nonlinear forecasting advantage that repeated across three visits. It recurred in 55 of 56 extra visits. Removing known periodic variability accounted for the apparent advantage under the stated test. A laboratory laser showed the stronger short-horizon signature without carrying a message.

![One-step prediction scores for 56 sectors before and after removing repeated orbital or rotation structure.](cycles.png)

The plotted score is one minus mean squared prediction error divided by observed variance. It is one part of a multi-part decision. [Figure code](figure.py) · [Additional visits](epochs.csv) · [Orbital check](orbit.csv)

## Why try active stars?

A pre-existing nonlinear oscillator could supply a bright carrier if a weak intervention could select future states. A controller needs access to its state and a way to perturb it. The observer needs enough time resolution to see the response. [Controlling a laboratory oscillator](https://doi.org/10.1103/PhysRevLett.73.1781) demonstrates the principle. We have no evidence that a star can be controlled this way. Optical intensity can reveal predictable structure over a limited interval. It cannot measure the gain from an intervention we never observed.

The [new sample](../return_visits/README.md) contains 138 stars with at least five previously catalogued outbursts and a reported peak of at least 5% above baseline. All 414 selected two-minute light curves were retrieved. None is a flare-selection sector. A separate [182 planet hosts](../grammar_visits/README.md) form a retrospective comparison. The samples differ in brightness, activity, cadence coverage and selection. No inference about the prevalence of life follows from comparing them.

## Two forecasts

1. **Short-lived predictability.** Can a local predictor using the last five values beat a linear fit on the same inputs and then lose skill at longer delays? We required a one-step score of 0.40, a gain of 0.06 over the linear prediction and a loss of 0.18 by step 16, in both stellar channels, without a similar sky crossing. We learn from corrected flux in A and use those examples unchanged for predictions in B and C. Detrending, normalization and clock estimates use an entire piece or visit. These are batch diagnostics. A decline in skill does not measure a Lyapunov exponent.
2. **Balanced orderings.** Four distinct brightness samples can occur in 24 relative orders. There are exactly 76 ways to permit half while leaving all six possible orders equally represented after deleting any one position. For instance, all even permutations work. The receiver learned one such set without knowing the source alphabet. We tried both rolling windows and separate frames with one alignment per visit. This differs from the earlier [absolute brightness bins](../grammar_optical/README.md). Local order survives any common increasing transformation of four measured values. The preprocessing can still change it.

The [protocol](protocol.md) gives the grid, alignment, balance and coverage rules. [A](A.csv) selected the models, [B](B.csv) and [C](C.csv) tested them. We evaluated every frozen choice even after a selection failure. The [A lock](A_lock.json) predates B scoring. We recorded the [A/B checkpoint](confirm_lock.json) before requesting the new C products. The design has no externally timestamped registration.

| Three visits usable | Active stars out of 138 | Earlier hosts out of 182 | Passed all three |
|---|---:|---:|---:|
| Short horizon | 115 | 169 | 0 |
| Rolling order | 115 | 171 | 0 |
| Framed order | 115 | 168 | 0 |

No A selection met every primary cut. HAT-P-17 alone passed the horizon test in B, missing in A and C. For the strongest recurring short-horizon example, TIC 269762258, the smallest gain over the two linear fits was about 0.037 in B, below 0.06. The best minimum ordering margins for the active sample were −0.099 rolling and −0.108 framed, both at TIC 149175965. These are shortfalls in a composite selection score.

## Where did some of the physical conditions occur?

Dropping the linear comparison and sky check, the short-term skill and subsequent decline repeated in both stellar channels at 24/115 active stars and 5/169 planet hosts. These are descriptive counts. After inspecting A and B we [specified a weaker check](activity_plan.md) requiring a positive advantage of any size over the linear model and the original sky veto. Three active stars met it in A and B. The prediction was at least two in C. All three passed in C at two minutes per step. No host passed across all visits.

| TIC | Corrected score in C | Linear score | Score at step 16 | Surrogates matching the advantage |
|---:|---:|---:|---:|---:|
| 38586438 | 0.946 | 0.944 | 0.459 | 1/99 |
| 269762258 | 0.683 | 0.638 | 0.354 | 0/99 |
| 308451526 | 0.871 | 0.838 | 0.459 | 0/99 |

The [surrogates](surrogates.csv) match the piecewise distribution exactly but Fourier amplitudes approximately. Median relative spectral mismatches were 5.9–7.9%. These comparisons do not control for star selection or periodic structure. [Removing high-range pieces](trim.csv) in C brought TIC 269762258 below the skill floor.

### Every additional eligible visit

We [fixed the checks](epochs_plan.md) and obtained [56 further sectors](../return_epochs/README.md), outside A, B and C. The table counts weak passes. The periodic template is the median in 128 phase bins, fitted separately in each aperture. The shifted comparison uses a period 7.3% longer. The last column independently removes the highest-range tenth of pieces without phase subtraction.

| TIC | Full | First adopted period | After subtraction | Shifted comparison | Trimmed |
|---:|---:|---:|---:|---:|---:|
| 38586438 | 30/30 | 1.111285 d | 0/30 | 30/30 | 27/30 |
| 269762258 | 4/4 | 0.331140 d | 2/4 | 4/4 | 1/4 |
| 308451526 | 21/22 | 0.789353 d | 0/22 | 21/22 | 22/22 |

The first star is a [catalogued eclipsing binary](https://tessebs.villanova.edu/38586438). The other periods come from the [flare selection catalogue](../return_visits/selection.csv). The untrimmed data produced no full primary passes. Trimming alone created six individual primary passes, one for TIC 269762258 and five for TIC 308451526. Changing the retained pieces and their normalization can change the decision. These visits are correlated observations of three stars.

### The two remaining crossings

Sectors 66 and 67 of TIC 269762258 survived the first subtraction. [Czavalinga et al., Appendix, p. 15](https://publicatio.bibl.u-szeged.hu/39092/1/aa45300-22.pdf#page=15) report an eclipse timing period of 1.324600 days, nearly four times the catalogue value. In a separate [exploratory check](orbit_plan.md), subtracting this waveform removed both crossings. Across all seven visits including the A training self-test, the orbital template explained a median 88.8% of variance. The weak rule passed 0/7 after subtraction and 7/7 for the displaced period.

Training the template on alternating orbits and applying it to the others gave median explained variance 88.5% and a median prediction score of −0.108. At the shorter period that alternating procedure also removed all weak passes, but the median score stayed at 0.768 and residual variance increased. Losing a pass alone cannot identify the correct period. All these fits are sensitivity checks, without a claim that every variation is explained.

## Does the receiver respond to a real chaotic source?

Yes. The [Santa Fe A laboratory record](https://www.cambridge.org/core/books/abs/nonlinear-time-series-analysis/description-of-the-experimental-data-sets/BFA3F8C8B2E62A9E23F8A46371E18BD1) contains measurements of a far-infrared laser in a chaotic regime. We used the first 9,984 samples of the [10,093-sample series](https://github.com/reservoirpy/reservoirpy/blob/692177da5121eee71597159e2abb21a1c6a25d18/reservoirpy/datasets/santafe_laser.npy) in three successive sections. On the last section the frozen predictor scored 0.936 at one step and 0.730 at sixteen, versus 0.722 for a one-step linear fit. All three sections passed the single-channel condition. So did 24/24 noisy skew-tent controls. None of the 24 trials each of a linear autoregression, smooth sinusoid and synthetic flare process passed all three sections. This [benchmark](benchmark.csv) neither models a TESS light curve fully nor identifies intent.

## Can the ordering search recover a planted restriction?

Each [trial](injection_plan.md) uses three real visits to one of 24 stars, including 12 from each panel. The receiver relearns its settings each time. The table counts recovery of the correct set and duration in all three visits among all attempts. The synchronized clock holds each level for three detector exposures. The blind clock has an independently estimated noninteger duration and a small change across visits.

| Planted ordering | Six-minute synchronized grid, 1% | Blind clock, 1% | Blind clock, 0.3% |
|---|---:|---:|---:|
| Framed | 20/24 | 10/24 | 8/24 |
| Rolling | 12/24 | 6/24 | 5/24 |

Two synchronized frame examples also passed the rolling check. No unrestricted, changed-mask, repeated-motif, sinusoidal or untouched control passed. For the 1% blind rolling examples all six recoveries came from the planet-host comparison panel. Active variability can obscure the proposed restriction. The injections enter archived photometry after extraction. [Full results](injections.csv) include coverage and wrong settings.

All 76 balanced sets allow a stationary rolling process with one bit of ordinal entropy per step. They also allow a periodic realization or mixture with zero entropy rate under the same four-point statistics. See `Griboedow/chaos-attractor-lab`, `docs/frontier-order-words.md`. Longer histories and independent controls are essential even after finding a perfect match.

## Reproduction

Run `python verify.py` offline in the [project environment](../../requirements.txt). The check covers the six locks, masks, frozen decisions, follow-ups and injection summaries. With the optional laser cache it reruns the laboratory forecasts. For a full replay obtain the [earlier host data](../grammar_visits/README.md) first. Use a disposable checkout for regenerating frozen artifacts. File hashes require the same numerical environment. The laser is retrieved and verified by [activity.py](activity.py).

```sh
python ../return_visits/fetch.py A B
python survey_paths.py A
python survey_paths.py B
python ../return_visits/fetch.py C
python survey_paths.py C
python activity.py
python ../return_epochs/fetch.py fetch
python epochs.py
python orbit.py
python injections.py
python figure.py
python verify.py
```
