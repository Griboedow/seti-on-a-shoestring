# How much light does a smaller intervention require?

The [first simulations](recovery.csv) detected no interventions of ±4% with an area scale of 32. We checked the prior [experimental motivation](https://doi.org/10.1103/PhysRevLett.70.3031) and the existing receiver studies. This follow-up holds either the relative or the absolute intervention fixed. It is an injection study on the same recorded noise, with no new sky selection.

Predict that the unchanged two-branch and irregularity checks recover more ±4% cases at area scale 96 than at 32, keeping the relative step fixed. Separately compare A = 96, d = 0.04 with A = 32, d = 0.12. The two settings have identical absolute input displacement A × 0.75 × d = 2.88 code units per channel integrated over one native sample, before rounding and clipping. Their dynamics differ. Equality of their recovery rates is not assumed.

Use the same 112 placements. Change the initialization of every generated train from 25193 to 63841 and the permutation seed from 26433 to 53176. Preserve each placement's hidden peak position, phase, underlying random bits and background across the three conditions. Report both detection criteria and paired gains and losses. No change to receiver thresholds.
