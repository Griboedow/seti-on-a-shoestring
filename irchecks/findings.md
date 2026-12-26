# Did four infrared predictions hold up in later visits?

**None of the primary targets passed both stages.** A magnetic binary kept a strong correlation but changed too much for the prediction. One field comparison crossed both thresholds. Its result depended on the local calibration.

We reused [NEOWISE](https://irsa.ipac.caltech.edu/Missions/wise.html) measurements previously studied in [two-state searches](../switching/findings.md) and [binary comparisons](../magnetic/findings.md). The [plan](plan.md) fixed these tests before computing the new scores. The earlier studies already examined both time ranges. This is a retrospective check.

| Prediction | Eligible primary stars | Passed early | Passed both |
|---|---:|---:|---:|
| W2 follows a fixed negative slope against W1 | 53 | 0 | 0 |
| W1 and W2 trace the same two-year loop a quarter cycle apart | 53 | 0 | 0 |
| Both bands keep fading at one fractional rate | 53 | 1 | 0 |
| W2 mean follows 0.8 times its orbital semiamplitude | 79 | 2 | 0 |

The first three rows use the same [53 infrared outliers](https://arxiv.org/abs/2403.18941). The fourth includes 51 detached systems, 22 polars and six other magnetic systems, excluding LHS 1817. We required eight visits per half and at least three in each approximate scan direction. We removed separate direction means in each half to reduce annual artifacts. A score of 0.50 means the prediction halves squared error relative to those means. Negative scores mean larger errors. Passing also requires the planned sign and amplitude cuts. [Counts](summary.csv) · [Individual scores](scores.csv)

![Measured changes versus the fixed predictions for a polar and a field comparison](comparison.png)

## Opposite changes

Only one of 759 field sources passed both stages. [C19, slot 8](../switching/fields.csv), AllWISE J152326.10+012443.5, gave a fractional W2/W1 slope of −1.80 from nine early visits. Its score fell from 0.784 to 0.508 on ten later visits. Omitting one later visit at a time gives −0.156 to 0.577. Reversing the field correction and refitting the early slope gives scores of 0.324 and 0.488. Later median fractional errors of 4.0% and 7.6% are comparable to the measured scatter.

Within scan directions, 166 of 14,400 later permutations scored at least as well. This check is exploratory. The source was picked after inspecting both halves of hundreds of comparisons. It cannot support a discovery. Even a robust negative slope would leave the total infrared power unknown.

## Two-year loops and fading

The loop test found no early match even among the 759 field sources or ten additional warm dust stars. Its fixed two-year clock samples about four visits per cycle. It misses other periods, variable delays and unequal amplitudes. We omitted the duplicate D05 field, keeping C50.

[C16](../switching/cohort.csv) predicted a 1.87% annual decline. The later visits were much flatter. The weaker band score fell from 0.544 to −18.87 (adjusted rank 0.990). This tests whether the rate continued, allowing each time range its own baseline. Among dust comparisons V488 Per passed early, then scored 0.083.

## Orbital modulation

Both early matches were polars. UZ For scored 0.546 early and 0.246 later. V1043 Cen led with 0.604. Its later correlation was 0.888, with a four-test adjusted permutation rank of 0.0036. Yet the fixed relation scored **0.347**. A descriptive fit to the later data gives 3.17 mJy change in mean per mJy of semiamplitude, compared with the predicted 0.8. The 0.50 cutoff was missed every time we removed one later visit.

An exact recount gave 72 of 86,400 permutations at least as high as the V1043 Cen score. This rank assumes seasons within direction are exchangeable. A shared decline weakens that assumption. Removing linear trends gives a score of 0.166. Using uncorrected amplitudes gives 0.347. The mean and amplitude come from the same scans, and subtracting noise power clips five of eleven later amplitudes to zero. Changes in accretion are plausible in a [polar](https://doi.org/10.1088/0067-0049/219/2/32). The earlier [weak W3 comparison](../magnetic/findings.md) for this same system also remains inconclusive. [Exploratory checks](diagnostics.csv)

## Sensitivity

[Signals added to measured visits](recovery.csv) passed the two score and amplitude screens as follows. These checks omit extraction losses, competition for nomination and permutation cutoffs.

| Added signal | Smaller change | Larger change |
|---|---:|---:|
| Opposite waves | 4% · 300/759 | 10% · 650/759 |
| Quarter-cycle loop | 4% · 169/759 | 10% · 672/759 |
| Common fading | 1.5% per year · 289/759 | 3% per year · 524/759 |
| Variable orbital component | 4% · 15/79 | 10% · 34/79 |

Wave sizes are semiamplitudes relative to early median flux. The first three rows use field stars. The fourth adds changes to already fitted amplitudes and means of the binary sample. Weak signals often fail, especially in binaries. These counts give no population limit.

Run `python checks.py`, `python diagnostics.py`, `python figure.py` and `python verify.py` here with the [project dependencies](../requirements.txt). The inputs are archived in the repository. No archive query is needed.
