# The field remains unknown

The [fixed wing pattern](protocol.md) ranked a magnetic white dwarf above its ordinary match **43.8%** of the time at the expected dilution. We required 80%. Hβ and Hγ scored 48.4% and 41.4%. Even without the red star or added noise, the joint score was 33.3%. We left the Hubble spectrum of LHS 1817 unopened.

At 454–470 nm, [Gaia controls](anchor.json) predict 42.4% white dwarf light. We compared [eight magnetic stars with 24 matched stars](spectra.csv) across 42 ordered pairs of different [M dwarfs](https://archive.stsci.edu/hlsp/muscles). These reuse spectra. Only eight magnetic objects are independent. Exact field estimates [can differ](https://arxiv.org/abs/1001.1359).

[By star](by_star.csv) · [Dilution and noise](sensitivity.csv)

After the [Gaia controls](../zeeman/findings.md), run `anchor.py`, `controls.py`, `power.py`. The latter removes a quadratic continuum and integrates Gaussian noise analytically at 12 Å intervals. [STIS flags](https://hst-docs.stsci.edu/stisdhb/chapter-2-stis-data-structure/2-5-error-and-data-quality-array) 16, 1024 and 2048 are allowed.
