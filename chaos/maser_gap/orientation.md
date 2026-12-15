# Can another product check the polarization phase?

The initial [conjugacy check](checks.json) failed. In both station spectra the archived LR channel was numerically close to RL, even for large imaginary parts. For a true same-station coherency the other hand should be its complex conjugate. We cannot use these columns as a pair to solve for Stokes parameters. The primary analysis used just column RL and retained independent stations. Before using any **cross-station** visibility, check its consistency with that column.

For a compact component, write the visibility matrix in circular hands on baseline JB–WB as V = g a b† in the fully polarized limit, or more generally as a common fringe times the source coherency with separate complex receptor gains. [VLBI cross-hand ratios](https://doi.org/10.1088/0004-637X/706/2/1353) remove a common fringe. Within each of the same three frequency bins, with the first hand at JB and second at WB, form

* JB proxy `RL conj(LL) + RR conj(LR)`.
* WB proxy `RL conj(RR) + LL conj(LR)`.

Sum each over the three bins. For a single unresolved polarized feature, the corresponding same-station RL phases should agree up to leakage, background, averaging and noise. No offset or gain is fit. Reversing the convention for both stations leaves the original sign comparison invariant after exchanging command labels. Unequal reversals would be a serious problem for a common angular change.

Use positive weights and finite products for all four cross-station products in each bin. Compare only positions 0,1,3 from primary frames, in each window. Require ≥24 complete frames, and <10° wrapped angular RMS relative to the archived RL at **both** stations in each window to accept the printed orientation as consistent with the interferometer. Also report the RMS against its conjugate and compare three-read residuals. Use the same tests at +90 channels without requiring a hit there. Explicitly measure the relative disagreement between the two nominal autocorrelation hand columns as printed. No new sky search, new frequency choice, or change to the scores follows. Check on the same recordings with no independent site added.
