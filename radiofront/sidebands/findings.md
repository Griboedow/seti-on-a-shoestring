# Sideband spacings did not transfer between methanol lines

**No pair met the four-sideband rule in 89 clumps.** In [the planned test](plan.md), each 84.5 GHz spectrum selected a spacing of 16–26 channels. At 95.2 GHz only 15 of 89 pairs had a positive score on both sides at that spacing. The average weaker side scored −1.03. Taking the weaker of two noisy measurements tends to give a negative value.

![Simulated fixed-frequency sidebands on an observed spectrum and population permutation test](transfer.png)

The total score advantage over matching velocity was −2.36. Pages 7–204 contributed −10.23 from 48 pairs, later pages +7.87 from 41 pairs. Reassigning offsets within neighboring groups of pages gave **p = 0.320** (4,095 permutations). This comparison keeps the optimized lower pair and changes only the spacing tested in the upper spectrum. No permutation produced a local flag. Retaining alternate pages in consecutive eligible runs gave 71 pairs, p = 0.063 and mean upper score −0.89. No other transition reached a weaker-side score of 4.5 in [32 usable controls](controls.csv), including 24 at about 108 GHz.

## How strong would modulation need to be?

Each simulation split the central component, retained the actual wings and noise, and repeated selection. The table counts complete population tests and trials containing at least one local flag, each out of 64. At β = 0.4 each first sideband receives 3.84% of the original power. At large β many central peaks fall below threshold or their displaced power raises the noise estimate.

| Injected population | Median retained pairs | Population passes | Any local flag |
|---|---:|---:|---:|
| All, β = 0.4 | 84 | 64 | 64 |
| All, β = 0.75 | 62 | 64 | 64 |
| All, β = 1 | 41 | 64 | 64 |
| All, β = 1.3 | 32 | 58 | 64 |
| 20% random, β = 1 | 80 | 4 | 62 |
| Equal velocity, β = 1 | 41.5 | 0 | 1 |

A sparse population is easy to miss in the pooled test. Even gas-like components can trigger an isolated flag. These simulations assume ideal modulation of both complete cores and source-dependent spacings. The results do not cover a single universal clock, much fainter components or a modulation seen in only one line. Clump overlap, blended gas velocities and a common spectrometer limit interpretation.

## Data checks and replay

Of 408 appendix pages, 390 furnished paired grids. Four lacked 84 GHz coverage and 14 more lacked enough interior bins or a usable grid. We excluded six example pages, leaving 384 pairs before line selection. There were 141 eligible 84 GHz lines and 127 eligible 95 GHz lines separately. The inferred channel pitches agree within 0.018% across paired plots when each pair shares its velocity span. The typical 60 km/s window gives 0.1953 MHz per channel. Pages 124 and 246 appear narrower in velocity. Only 246 passed selection. All comparisons use native channel offsets.

[Profiles](profiles.npz) are digitized drawing heights from Wenjin Yang's [Appendix A](https://doi.org/10.5281/zenodo.7442831), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The array is indexed by page minus one, band in [grid.csv.gz](grid.csv.gz) and ascending plot x. Heights include arbitrary plot offsets. Frequencies of the last six controls are rounded labels. An independent decoder read the original PDF vertices of all 768 validation traces in paired grids, agreeing within 0.020 drawing units. A scalar implementation reproduced all 89 selections and scores.

From this directory run `python search.py` and `python figure.py` using the repository environment. To rebuild from the checked PDF run `python extract.py` first with Poppler's `pdftocairo` (tested 25.03.0). Run `python verify.py` for the independent checks. A second extraction and analysis reproduced the arrays and [scores](scores.csv), [summary](summary.csv), controls and [recovery trials](recovery.csv) byte for byte.
