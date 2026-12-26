# Does one metal ratio predict another across a wide binary?

**The leading iron contrast was too small, and the nickel contrast went the other way.** None of 24 eligible pairs met all the cuts even in a descriptive scan. The test only covers a particular recipe for separating metal from rock. Natural core formation and magnetic aggregation could give similar patterns.

We used 12,617 line measurements for 50 stars in [Hawkins et al., table A1](https://doi.org/10.26093/cds/vizier.74921164). For each spectral line we compared the same transition in both stars, then paired different elements with approximately matched temperature sensitivity. The [plan](plan.md) fixed the contrasts before scoring. The six elements contributed [608 matched comparisons](matches.csv) across three ratios. We used different lines in the prediction and check, with shared spectra and fitted atmospheres.

The [forecast](forecast.md) for WB05 was a difference of −0.058 dex in each ratio, just below the required magnitude of 0.060 dex. Its two stars differ by only 32 K in the published fit. Positive differences mean a higher ratio in A.

| Ratio | Matches | Median difference (dex) | Scatter scale | Range after omitting one match | Without sensitivity matching |
|---|---:|---:|---:|---:|---:|
| Fe/Si, selection | 9 | −0.058 | 0.020 | −0.063 to −0.045 | −0.051 |
| Ni/Cr, prediction | 13 | +0.030 | 0.038 | +0.023 to +0.048 | −0.001 |
| Co/Mn, extra check | 4 | +0.135 | 0.140 | +0.124 to +0.145 | +0.122 |

Substituting the nickel ratio of a different pair gave an error no larger than the true one in 19 of 23 cases. Only 11 eligible binaries had two or more cobalt comparisons. The sign of the matched nickel result survived every single omission but depended on whether we matched lines. [Individual ratios](ratios.csv)

## Would selective enrichment have been visible?

At a fixed hydrogen inventory, 0.06 dex means a 14.8% increase. For a [0.02 solar mass envelope](https://arxiv.org/abs/2210.12121) with [solar hydrogen mass fraction 0.7438 and log iron abundance 7.46](https://arxiv.org/abs/2105.01661), that alone takes about 1.17 Earth masses of iron. This scale assumes homogeneous mixing with no diffusion. It is an illustration, not an envelope model for WB05.

We [added the same logarithmic change](trials.csv) to iron, nickel and cobalt in one pair at a time, trying both signs. The altered pair had to win selection and pass in the injected direction.

| Absolute change | Recovered among 48 placements |
|---|---:|
| 0.06 dex | 2 |
| 0.10 dex | 14 |
| 0.20 dex | 18 |

Even strong signals often miss. Adding a signal preserves the original differences between ratios, so the fixed tolerance still rejects backgrounds that disagree. The two signs reuse the same 24 pairs. Neither changing iron alone nor shifting all six elements together passed any of 144 placements per control.

## Replay

Run `python metals.py`, `python metals.py --validate`, then `python verify.py` in this directory with the [project dependencies](../requirements.txt). The first two commands retrieve the line catalog and stellar parameters from VizieR, check their content excluding server comments and cache them under `scratch/`. The third checks matching, leave-one-out ranges and recovery totals offline.
