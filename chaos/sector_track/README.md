# Following a changing polarization angle without pilots

**Local forecasts recovered all 24 simulated two-sector patterns on FRB 20190617A. A frozen early direction recovered none.** This was a targeted revisit of a [known miss](../chime_grid/README.md). A different burst with a published polarization swing lacked early exposure at the primary resolution. A predeclared diagnostic at 10.24 µs recovered 24/24 there only when the receiver also estimated a local slope. No unmodified record passed.

![Comparison of later angular projections at matched exposure. Position-angle evolution in the second record requires a slope estimate at the intermediate resolution.](tracking.png)

## Why the history helps

For M sectors let zₜ = exp(iMθₜ), with θ the phase of the complex linear polarization. The receiver knows M and when to read. A doubling fractional coordinate inside each sector predicts two products, Dₜ = zₜ² conj(zₜ₊₁) and Eₜ = zₜ⁴ conj(zₜ₊₂). The sector numbers cancel. Since Eₜ = Dₜ² Dₜ₊₁, these checks are dependent.

The [receiver](tracker.py) estimates the orientation of Dₜ from up to 40 earlier pair products. The latest input angle is at t−1. It either holds the recent mean or extrapolates the slope between two 20-tick blocks. If the estimated direction at t is a and its slope b, the predicted direction of Eₜ is 3a+b. We also check the variation of individual angles after removing the estimated axis, and agreement on the **change** in sector number between adjacent eligible samples. Missing times stay on the original clock. This avoids assigning an absolute label convention across gaps. The [uncertainty bounds](../sector_bound/README.md) show why drift and measurement noise limit the forecast.

## Can the inserted pattern be found?

The [protocol](protocol.md) fixes a two-sector test and two diagnostic orders. Each cell below counts recoveries out of 24 after the blank and reverse checks. For the primary simulation the same measured angles are rotated with a different simulated label sequence each time. The angular projection at the true order is identical across those draws and the unaltered record. Success depends also on the corrected phase spread and label changes. There are four separate burst backgrounds, with three time resolutions on the fourth.

| Source and time step | Frozen | Local mean | Local slope | Interpretation |
|---|---:|---:|---:|---|
| 20190624B, 2.56 µs | 24 | 23 | 24 | Original development event |
| 20190423A, 2.56 µs | 24 | 24 | 24 | [Reduced frequency coverage](../chime_grid/partial.md) |
| 20190617A, 2.56 µs | 0 | **24** | 24 | Revisit forecast passed |
| 20221022A, 20.48 µs | — | — | — | Primary test unavailable |
| 20221022A, 10.24 µs | 0 | 0 | **24** | Diagnostic only |
| 20221022A, 2.56 µs | 0 | 0 | 0 | Diagnostic only |

On 20190617A the late two-step projection rose from −0.613 to +0.661 with the local mean. Both frequency sets got the simulated change right on 92.2% of weighted pairs, or 61.1% of all scheduled late pairs with missing ones charged as errors. On the [reconstructed swing](../swing_track/README.md) at 10.24 µs the local slope gave +0.495, 91.9% and 58.3% respectively. At 20.48 µs only 15.9 effective triples remained early after accounting for the history, below the required 32. At native resolution the local mean gave +0.166 early against the +0.18 minimum. These results cannot establish an optimal time step for a new burst.

## Alternatives

On the 20190617A revisit and the 10.24 µs diagnostic, centered PSK, smooth rotation, unrelated labels, unrelated fractional phases and a single occupied sector all gave zero accepted two-sector trials. An advancing counter always has the same modular increment, so it fails the diversity requirement for changes. This test assumes varied adjacent symbols.

A six-state fractional cycle with new labels passed the forward local-mean check in 24/24 trials on both of those records. The reversed control vetoed all 24. At native resolution on 20221022A it was accepted in 24/24, where the reversed control lacked early coverage. A failed veto on insufficient data gives no protection. A finite clock can also imitate the law itself. [All controls and scores](trials.json) include raw and post-veto counts. Full-record brightness selection and the cut are fixed before angular analysis. The causal claim concerns which angles inform a local forecast.

## Reproduce

Run `python -B verify.py` offline to recompute the 18 combinations of record, resolution and order and the full comparison. The verifier also changes all angles at and after selected forecast times, fits the earlier blocks by direct indexing, and checks exact label changes through repeated phase wraps. Use `python -B figure.py` for the plot. The [selection](plan.json) and [implementation](implementation.json) point to the source reductions. The [CHIME/FRB data](https://doi.org/10.11570/23.0029) and the [Nimmo et al. release](https://doi.org/10.5281/zenodo.13954067) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) are credited with processing details on the linked measurement pages.
