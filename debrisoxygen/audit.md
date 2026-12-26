# Independent checks on the two strongest systems

These are retrospective checks. The [oxygen screen](plan.md), [mineral screen](minerals.md), [revised contrast](contrast.md) and [PG stress test](PG1225.md) retain their original rules. I compared the pinned [column definitions](https://github.com/andrewmbuchan4/PyllutedWD_Public/blob/9738ca37ca83710c9aca4b943701373686e07033/README.md#input), earlier project studies and the original measurements. [Xu et al. (2013), §4.2](https://arxiv.org/pdf/1302.4799#page=19) explicitly report enhanced Ca and Ti. [Xu et al. (2017)](https://arxiv.org/abs/1702.02868) report volatile-rich material. The question here is how the allowed mixtures, uncertainties and delivery times affect the two selected diagnostics.

## Scope of the audit

I already calculated the exact upper bound for PG 1225−079, noticed the alternative ultraviolet iron estimate and tried the older settling times at WD 1425+540. Before applying the exact two-sided calculation across the tables, I expect every exact interval to lie within its original outer interval. Check both ends of all [original](original_contrast.csv) and [transfer](transfer_contrast.csv) contrasts at 0, 1 and 3 Mg times. Check changes of classification, without replacing the declared results.

* For PG 1225−079 check the upper endpoints in each sinking model and the age at which each margin reaches 1.644854. Repeat with the separate ultraviolet Fe estimate in [Xu et al. Table 2](https://arxiv.org/pdf/1302.4799#page=6) and leave all five other abundances unchanged.
* For WD 1425+540 combine both atmospheric models from [Xu et al. Table 1](https://arxiv.org/pdf/1702.02868#page=7) with the compilation and the printed settling times. Repeat the one-Mg-time shortfall test with and without carbon. Keep each choice of Mg time explicit. Check results by integrating out the oxygen abundance analytically before numerical averaging over the other elements.
