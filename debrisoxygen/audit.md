# How much depends on the atmospheric measurements?

**The exact mixture calculation preserves all 90 screening decisions. Using a different published iron measurement or a different settling model matters much more.** These [retrospective checks](https://github.com/Griboedow/seti-on-a-shoestring/blob/0be722e4722a608f6c4fd134de91fcf098c69af3/debrisoxygen/audit.md) leave the [original](findings.md) and [revised](material.md) tests unchanged.

## PG 1225−079

[Xu et al. (2013), §4.2](https://arxiv.org/pdf/1302.4799#page=19) already reported enhanced Ca and Ti. We asked whether either contrast can be attained by any mixture of 958 stellar templates delivered within one Mg settling time. Both measured values exceed their exact upper limits.

| Contrast | Measured, dex | Exact upper limit with overshoot | Margin in quoted errors |
|---|---:|---:|---:|
| Ca / √(Mg Si) | −0.585 | −0.87574 | 2.51 |
| Ti / √(Cr Fe) | −1.105 | −1.23030 | 2.49 |
| Same Ti contrast using ultraviolet Fe | −1.090 | −1.23030 | 1.16 |

The adopted Fe abundance, −7.42 ± 0.07 dex from 28 optical lines, agrees with −7.45 ± 0.23 from six [ultraviolet lines](https://arxiv.org/pdf/1302.4799#page=6). [Xu et al. §3.5](https://arxiv.org/pdf/1302.4799#page=11) favor the more precise optical value from [Klein et al. Table 5](https://arxiv.org/pdf/1108.1565#page=29). Substituting only the ultraviolet estimate moves the Ti contrast *farther* above the limit, but the propagated error grows from 0.050 to 0.121 dex. It misses the 1.645 criterion even for a burst today. The Ti and Cr measurements are unchanged, so this is a check on precision with no independent confirmation of the full contrast.

With the adopted optical Fe, the Ti margin reaches the threshold at **1.772 Mg times** with overshoot and **1.669** without. These agree with the first failed grid steps of 1.80 and 1.70. With the [2013 times](https://arxiv.org/pdf/1302.4799#page=9), the Ti upper limit never increases and the margin remains 3.59. In the [age table](audit_pg.csv), zero means already below threshold and infinity means no crossing under that model. A common time history or common composition across the two element groups could impose further restrictions.

<a id="oxygen"></a>

## WD 1425+540

[Xu et al. (2017), Table 1](https://arxiv.org/pdf/1702.02868#page=7) lists two abundance determinations using hydrogen inferred from Balmer lines (I) and Lyα (II). Model I matches the [compilation](sources.csv). We tried both with the printed settling times and with the stored ones. The table gives the fraction of 65,536 perturbations with a shortfall at one Mg time. Dry capacity includes the original 25% allowance. The last column also allows two oxygen atoms per carbon atom.

| Abundance model | Settling model | Mg time, Myr | Dry allowance | Including CO₂ |
|---|---|---:|---:|---:|
| I | Compilation | 1.520 | 94.4% | 67.1% |
| II | Compilation | 1.520 | 94.8% | 69.3% |
| I | Xu et al. | 1.303 | 98.2% | 75.0% |
| II | Xu et al. | 1.303 | 98.6% | 77.1% |

Only the settling times printed by Xu et al. give a dry shortfall in at least 95% of draws. Those times make oxygen and magnesium sink at almost the same rate. For model I the maximum fraction of the measured oxygen supplied by dry material falls from 33.8% to 23.5% and the minimum lookback rises from 3.76 to 6.47 Myr. The [screen](plan.md) required agreement with both interpolated grids. Neither passes, even after changing log g from the compilation's 8.04 to the [paper's 7.95](https://arxiv.org/pdf/1702.02868#page=4) at fixed 14,490 K. Each interpolation uses the corresponding log Ca/He, −9.26 for I or −9.31 for II. Including carbon removes the 95% discrepancy in every case.

The [oxygen table](audit_oxygen.csv) also checks the perturbation fractions by integrating out the independent Gaussian log oxygen abundance at each simulated capacity. Eight scrambled Sobol sets of 32,768 draws each sample the other five abundances. Their pooled estimates differ from the original random-draw estimates by at most 0.17 percentage points. The closest modern case (II, log g = 7.95, with overshoot) gives 94.92% in the draws and 94.86% by integration. The spread column gives the standard deviation across the eight sets. These fractions depend on the assumed oxides and errors. They cannot establish the presence of water.

## Why two ages suffice for both contrast bounds

Write x = X/D, y = Y/D for the [surviving atom counts](minerals.md). Mixtures are convex combinations in this plane. We want the extrema of log₁₀(y/√x).

* **Maximum.** If each component satisfies Y ≤ k√(X D), the sum satisfies it by Cauchy–Schwarz. For each template the log contrast is linear in age with slope (1/(2τₓ) + 1/(2τᴅ) − 1/τᵧ)/ln 10. Either the oldest or the freshest single component therefore attains the upper limit.
* **Minimum.** Find the minimum of y/√x on the convex hull of just the two endpoint ages, checking edge interiors too. At the minimizer (a,b), the directional derivative toward any point of this hull is nonnegative. Thus y ≥ b(x+a)/(2a). For each template, log y is affine in age and log(x+a) is convex because x is exponential. Consequently log[y/(x+a)] is concave. The same straight-line inequality holds at every intermediate age and for every mixture. By the arithmetic–geometric mean inequality this guarantees y/√x ≥ b/√a, attained in the endpoint hull.

This argument concerns the scalar contrasts only. The full [two-dimensional regions](minerals.md) may still require intermediate ages. Both [exact limits](audit.csv) lie within the original outer polygons' contrast intervals. The largest adjustment is 0.00183 dex across 15 objects, two contrasts and three horizons.

Run [audit.py](audit.py) here after the [material calculations](material.md#reproduce). The code uses the pinned [input definitions](https://github.com/andrewmbuchan4/PyllutedWD_Public/blob/9738ca37ca83710c9aca4b943701373686e07033/README.md#input), checks the supporting line against every endpoint and independently interpolates the settling tables.
