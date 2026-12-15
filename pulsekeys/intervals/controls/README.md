# Can ordinary interference mimic sign-dependent timing?

**Yes. Positive interference spikes followed by exponential decay produced 112 small p-values in 2,048 noise-only series.** At the 1% cutoff, the primary 2/5-rotation detector triggered in 5.47% of these series (95% Wilson interval 4.56% to 6.54%). The 3/4 control triggered in only 32. A weak control response can therefore coexist with substantial bias in the primary timing.

The [calibration plan](plan.md) fixed five synthetic backgrounds and a paired reversal check. We used the [shared detector](../search/model.py) at amplitude 1.5. Each series contributed 20 blocks of 32 rotations. The exact two-sided signed-rank test assumes independent fair block signs conditional on their magnitudes. Interference with a preferred direction in time can violate that assumption.

## Counts per 2,048 series

The strict cutoff is 0.025/127, about 0.000197. Counts refer to the rank test before any additional candidate filters. With 20 untied ranks and independent fair signs the attainable expected counts are 19.32 at 1% and 0.34 at the strict cutoff.

| Synthetic background | 2/5 at 1% | 2/5 strict | 3/4 at 1% | 3/4 strict |
|---|---:|---:|---:|---:|
| Gaussian white noise | 12 | 0 | 25 | 0 |
| Stationary AR(1), coefficient 0.85 | 12 | 0 | 15 | 0 |
| Three-rotation profile plus noise | 21 | 0 | **58** | 3 |
| Eight-rotation bursts at 10× noise | 18 | 1 | 20 | 0 |
| Positive impulses with decaying tails | **112** | 3 | 32 | 0 |
| Same tails and noise in reverse order | 112 | 3 | 32 | 0 |

Two excesses survived Bonferroni correction across the 20 planned one-sided binomial checks against the nominal probabilities. The adjusted p-values were 1.46 × 10⁻⁴⁴ for decaying tails at 2/5 and 1.34 × 10⁻¹⁰ for the three-rotation profile at 3/4. The small expected counts at the strict cutoff limit our ability to detect moderate inflation there.

The 10,240 independent series contain no encoded events. Reversing the tail series changed the mean 2/5 score from −1.013 to +1.013. All 4,096 paired checks across both timings preserved the two-sided p-value and reversed the score sign. The [full results](calibration.json) include sign counts, intervals and adjusted p-values. The simulations give no estimate of the prevalence of such interference in telescope data.

## Replay

Run `python calibrate.py --verify` here to regenerate the first, middle and last series of every condition and recompute all comparisons from [stored p-values and scores](ranks.npz). Run `python calibrate.py` for the full simulation. The arrays have axes for background, trial and timing. Both commands use NumPy and need no observational data.

## Subtracting the mean of the two neighboring rotations

The [diagnostic plan](../robustness.md) compared neighbor weights of 0, 0.25, 0.4 and 0.5 on 512 original series. At p ≤ 0.01, decaying tails gave 19, 42, 15 and 5 hits. White noise with injected events of height 1.5 gave 423, 371, 314 and 239. The chosen weight of 0.5 reduced sensitivity.

Each row below uses 2,048 fresh series at indices 2048–4095. The same 2/5 test ran before and after filtering.

| Background | Original at 1% | Filtered at 1% | Original strict | Filtered strict |
|---|---:|---:|---:|---:|
| White noise | 24 | 17 | 0 | 0 |
| AR(1) | 7 | 15 | 0 | 0 |
| Three-rotation profile | 13 | 34 | 0 | 0 |
| Variance bursts | 17 | 21 | 0 | 0 |
| Decaying tails | 98 | 18 | 2 | 1 |

Filtering reduced hits from decaying tails and increased them for the three-rotation profile. It cannot generate a candidate. Run `python diagnostic.py --verify` to reproduce both comparisons and the [paired counts](diagnostic.json).
