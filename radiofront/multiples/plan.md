# Exact harmonics across three maser lines of WX Serpentis

Could a weak seed at one maser frequency be multiplied and sent through gain at two other frequencies? A rotor's lines almost form an integer series. Centrifugal distortion shifts them enough that a frequency doubler and tripler would pick out **different gas velocities** in a stellar wind. A common Doppler factor preserves the frequency ratios. A relay at a different velocity or a sight line missing the required gain would spoil this construction. We assume neither that the gas performs the multiplication nor that amplification is assured.

## Prior checks

We searched OpenAlex, arXiv, Crossref and Zenodo for SiO monitoring, maser line overlap and stimulated transmission, read [Lim et al.](https://doi.org/10.3847/1538-4365/ad7d80) and checked this repository. The monitoring paper studied velocity evolution, flux ratios, pulsation and asymmetric outflow, including ordinary line overlap. The [earlier maser search](../../chaos/maser_targets/plan.md) measured individual radio lines. Here one 43 GHz peak must predict **both** a second and third harmonic on the same date, with no search over spacings.

Use the precise ²⁸SiO v = 1 rest frequencies in [Kim et al., table 1](https://arxiv.org/abs/1907.01825), also from the Korean VLBI Network. In order J = 1→0, 2→1, 3→2 they are 43.122080, 86.243442 and 129.363359 GHz. In the radio velocity convention, a base peak at v predicts

    v_j = c [1 − j ν₁ (1 − v/c)/ν_j],     j = 2, 3.

The offsets near zero velocity are −2.496 and −6.677 km/s, well above the published effective resolution of about 0.4 km/s. The WX Ser paper prints frequencies rounded to 1 MHz. Exact frequencies used by its reduction may differ. Repeat the score with its rounded values as a diagnostic only.

## Decision fixed before comparing the peaks

We inspected table headers, row labels, dates, counts of nonblank peak lists, layout and the published discussion. A few early edge rows had no higher lines yet. We have not matched the velocities.

* Parse the [table 3](https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/apjsad7d80t3_mrt.txt) peak lists by epoch and date. Require at least one reported peak in each transition. Use all valid peaks. Count an epoch once if a single base peak predicts both partners to within 0.4 km/s inclusive. Report separate two-line counts, ordinary shared velocities with no offset, reflected offsets of opposite sign and the rounded-frequency check.
* To control for pulsation, pair epochs in different optical cycles at fractional phase distance ≤0.15 on the circle. From eligible edges take the smallest phase difference first, breaking ties by earlier epoch then later epoch, without reuse. Compare the number of successes on those two dates with the number after swapping only the base peak lists. Use a one-sided exact sign test on pairs with unequal counts. Require p ≤0.01, correct triples on ≥25% of all complete epochs and more than for the reflected offsets. Require at least one in each chronological half, extra date in the second. Shared winds, changing velocity coverage and correlated dates can violate the sign reference. A perfectly static triple need not beat the swaps.
* Count how often any base peak would place both partners inside the published [table 7](https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/apjsad7d80t7_mrt.txt) velocity extents, allowing one resolution element outside each edge and treating missing edges as no demonstrated coverage. This is a feasibility check. A new gain path could extend the line.
* Run 1,024 injections, choosing a base peak uniformly per epoch. Add one partner to each higher list, rounding to 0.1 km/s after independent Gaussian perturbations of 0.1 or 0.4 km/s. Keep original peaks. At 0.1 also require the chosen base to put both nominal partners within the allowed extents or skip that injection. Compare injections with shared gas velocities instead of harmonic frequencies at the same 0.1 scatter. Use common draws from NumPy default_rng(50326), repeat the whole decision and report both visibility and recovery. No claim about subthreshold peaks or emitted power.
