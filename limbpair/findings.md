# Is one side of TRAPPIST-1 e persistently darker?

**No consistent lead or trail in four JWST transits.** Visits 001 and 002 preferred opposite signs at all four trial spacings. The formal [forecast](forecast.csv) picked extra absorption **behind** the planet by six planet radii, about 11–12 minutes. It failed the initial agreement rule. Visits 003 and 104 both gave the chosen sign, with a combined score of just **0.74** against the required 3.

![Four transit fits at different offsets, with simulation sensitivity for four opacity levels](visits.png)

The split follows the preselected IDs. The paper's dates do not run in numerical order. We [corrected the original date labels](plan.md#visit-labels-corrected-during-independent-review) during review. This is a transfer between visits, not a chronological forecast.

## What part of the transit survives a conventional fit?

We fitted 1,324 white-light measurements 12–50 minutes from mid-transit. A pair of equal-sized patches along the orbit changes which side of transit is darker. We measure the difference in opacity after projecting out the planet, a clock shift, duration, limb-to-limb gradient, equal patches and a smooth time baseline. The symmetric gap cuts out the transit center but misses the reported July flare peak near −15 minutes. [Design and prior work](plan.md)

At the selected distance only 24–27% of the weighted squared signal was independent of all nuisance terms. Specifically adding the timing term retained 90–93% of what the other terms had left. At the smallest distance, 2.1 radii, this last fraction was below half. This is a geometric loss, not an event rate.

| Transit in 2023 | Leading minus trailing opacity at six radii |
|---|---:|
| 001 · June 28 | +0.003% ± 1.130% |
| 002 · October 28 | −1.412% ± 1.091% |
| 003 · June 22 | −1.000% ± 1.127% |
| 104 · July 23 | −0.115% ± 1.419% |

The [two validation visits](late.csv) gave −0.657% ± 0.883%. Two- and five-minute noise blocks, a ten-second clock adjustment in either direction and a higher resolution integration all left the late score below one. A cubic baseline reversed its sign. [Selection estimates](early.csv) · [Predictions](transfer.csv) · [Controls](controls.csv)

As a retrospective check, we removed the interval −24 to −6 minutes used in one reduction in [Appendix A.3](https://arxiv.org/abs/2509.05414). Removing it only on July 23 gives a score of 1.15. Masking the same interval on every visit gives 1.02. The forecast remains unsuccessful. The offsets scale with the reported radius ratio on each visit (0.0696–0.0750), so they need not describe the same physical separation exactly.

## Would it have worked?

Adding one absorbing patch at the four tested distances and repeating the search gave 884 passes at 2% opacity and 6,969 at 5%, out of 8,192 trials at each level. Only 642 and 5,862 also identified the correct distance. Two trials passed without a patch, two with a ten-second timing error and none with a symmetric pair. The fits share noise scales, simulated residuals and the same underlying visits. Block signs do not recreate every possible stellar fluctuation. [Trials](recovery.csv)

A 5% opacity refers to the patch, **not 5% of the star**. Its projected area is one planet disk. This conditional test cannot exclude thinner material, a changing separation, an ordinary moon moving between transits or a symmetric belt. A repeated signal could also come from starspots or dust.

A [correlated noise check](noise.md) lowers the signed validation score to 0.23. Fitting the published Matérn covariance reverses both validation signs. In simulations with this covariance the original fixed scales pass 5.41% of null trials. A generalized least-squares fit passes only 14.67% of trials with a 5% patch. The fixed-scale recovery above can therefore be optimistic. These are conditional stress tests.

## Reproduce

From this directory run `python fit.py`, `python transfer.py`, `python verify.py`, then `python plot.py` in the [project environment](../requirements.txt). The code verifies the SHA-256 digest of the 51.9 MB [DREAMS archive](https://doi.org/10.5281/zenodo.16125662) and reads text inside it without running the authors' programs. The radial integral is checked against uniform disk overlap. The verifier also recomputes transfer decisions one trial at a time on a separate random sample.
