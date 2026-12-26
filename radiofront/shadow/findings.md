# Pulsar light at superior conjunction

**No recurring deep shadow.** We measured four nearly edge-on binaries at 61 distinct superior conjunctions. The lowest median flux relative to three nearby comparison orbits was 0.914. The [prediction](plan.md) required a ratio at or below 0.5 in both bands at the same orbital phase. Only seven conjunctions, all in B1855+09, had both receivers in the same orbit. Even there the lowest individual ratio was 0.659. This is primarily a test of persistence across orbits.

![Projected pulsar tracks across hypothetical screens and individual flux ratios](shadow.png)

| Pulsar | Hours behind model disk | Distinct passages | Groups low / L | Median ratio low / L | One-sided p low / L |
|---|---:|---:|---:|---:|---:|
| B1855+09 | 10.51 | 9 | 8 / 8 | 0.914 / 1.204 | 0.136 / 0.960 |
| J0740+6620 | 3.73 | 10 | 4 / 6 | 1.043 / 1.074 | 0.258 / 0.704 |
| J1614−2230 | 8.91 | 22 | 10 / 12 | 1.011 / 0.973 | 0.445 / 0.449 |
| J1909−3744 | 1.11 | 20 | 6 / 14 | 1.117 / 1.228 | 0.705 / 0.723 |

Each band needed p ≤ 0.0125 after accounting for the four targets. The low receiver was 430 MHz for B1855+09 and 820 MHz otherwise. L band is near 1.4 GHz. We used 82,980 channel measurements from 1,610 integrations, of which 1,567 met the quality cuts. Thirty-second timing shifts and changing sin i by one quoted standard error left every primary comparison unchanged. The opposite conjunction produced no pass. The [rank tails](results.csv) assume exchangeability within disjoint quartets. Changes in calibration or long-lived scintillation can break that assumption.

## What could have been seen?

The circular [model disks](geometry.csv) span radii of 0.53–2.29 million km. Each would subtend less than 0.45% of the full sky at the pulsar. The fraction of radio power intercepted depends on beaming. Minimum projected separations exceed 33 Einstein radii, far from strong gravitational magnification. This calculation says little about small opaque companions or weak or intermittent plasma absorption.

We injected equal losses across both bands on the observed sampling. The joint decision passed 0, 20, 384 and 512 out of 512 [trials](recovery.csv) at 25%, 50%, 75% and 90% loss. At 75% all 128 misses were J0740+6620, with just four low-band opportunities. A 90% / 25% chromatic control passed 0/512. Trials vary channel noise with the same sky variability, controls and observed inferior-conjunction veto. If eclipses remove entire pulses before the initial timing tables are made, the test can miss them. These conditional recoveries give no population bound.

After scoring we could check additional eclipse studies. A [close binary in NGC 6266](https://doi.org/10.1086/379190) shows irregular radio eclipses, while [J2051−0827](https://doi.org/10.1093/mnras/stab1811) can show large flux changes during an eclipse with little mean loss. The present test would be poorly suited to either behavior.

## Reproduce

From this directory with the repository requirements, run `python search.py && python verify.py && python figure.py`. The independent check solves the transit edges numerically, checks the flux medians in [matched visits](matches.csv) and uses inclusion–exclusion to recount rank outcomes. [Perturbed results](sensitivity.csv) use the same cuts.

To rebuild the three input files first run `python reduce.py`. It reads the initial narrowband tables and timing models in the [NANOGrav 15-year archive v2.1.0](https://doi.org/10.5281/zenodo.16051178) (639 MB, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [Agazie et al.](https://doi.org/10.3847/2041-8213/acda9a)). The reduced files retain model parameters, visit times and channel fluxes with errors. A replay from the archive reproduced those files and all result tables byte for byte.
