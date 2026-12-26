# How much steady radio emission can hide under stellar activity?

**Three of 31 stars with repeat ASKAP coverage failed a flat-spectrum benchmark.** The test is sensitive enough for this result to be informative on only a small subset. Ordinary flares and a spectrum turning over at low frequency can explain it.

[Croft, Table 2](https://arxiv.org/abs/2611.31943) lists 51 nearby VLASS matches, including one known false association. We [predicted](plan.md) a steady unresolved component with the same flux density across the bands and half the published 3 GHz brightness. A variable stellar contribution can only add to it. We required two ASKAP epochs at least seven days apart with upper envelopes below that amount.

| Star | 3 GHz benchmark (mJy) | Two ASKAP envelopes (mJy) | Maximum fraction under repeat rule | Minimum spectral index for half |
|---|---:|---:|---:|---:|
| V402 Hya | 1.32 | 0.78, 1.20 | 45.5% | +0.08 |
| HD 295290 | 3.33 | 2.24, 2.45 | 36.9% | +0.45 |
| BD+18 1512 | 4.57 | 2.46, 2.64 | 29.0% | +0.79 |

Only **BD+18 1512** clears the repeat requirement using direct detections alone. At 1,367.5 MHz it gave 1.17 mJy in 2021 and 1.00 mJy in 2024. The other cases rely in part on censored data. All three are already flagged as variable in the VLASS study.

## Checks

* On the [same-frequency check](check_plan.md), a later VLASS visit to BD+18 1512 gave **1.0 ± 0.3 mJy integrated**. That is already well below 4.57 mJy. HD 295290 fell to a cataloged peak of 0.85 mJy with no quoted uncertainty there. V402 Hya retained 1.6 ± 0.2 mJy integrated. [These VLA rows](vla.csv) share data with the published variability study. The apparent slopes need not be real instantaneous spectra.
* Requiring only one ASKAP visit would flag seven. With 40% attenuation instead of 20%, two stars still fail twice. At a quarter of the VLASS brightness no star fails twice. For flux density proportional to frequency raised to −0.7, 14 fail twice. At +2, none does. This last result shows why these observations alone cannot reject a [cold thermal tail](../cold/plan.md).
* In [simulations](sensitivity.csv) with Gaussian noise at the observed scales and no stellar contribution, only seven of the 31 had sufficient sensitivity to reject the half-strength benchmark when no source was added. A true steady fraction of 25% was distinguishable from 50% in more than 95% of trials for four stars. At 50%, no false rejection occurred in 100,000 simulations per star. These checks use a 5σ detection threshold on every simulated visit. The catalogs have additional selection and imaging systematics.

## Data and assumptions

[SRSC v2](https://doi.org/10.5281/zenodo.23875628) contains 45 of the 51 Gaia identifiers. Of 39 with unambiguous optical matches, 31 have usable repeat ASKAP observations. The known background case and LHS 1817 are outside that set. We kept 794 of 797 rows, dropping three detections lacking usable errors. These include 535 upper limits, 185 detections and 74 VASTER measurements. Removing VASTER changes no primary outcome.

Use the largest available local noise estimate and quoted peak error. Allow five noise scales above a detection or VASTER measurement. [The catalog](https://arxiv.org/abs/2612.12280) records many nondetections as three times the local RMS, but detects peaks above five. Allow **ten** noise scales for each such limit. Divide the resulting envelope by 0.8 for uncertain response. Five Gaussian scales give a single-tail probability below 3 × 10⁻⁷ before multiple looks. This is a conservative screening rule. Missed associations, variable coverage or extended emission may invalidate the bound.

For an unpolarized steady source, the stellar component must supply all circular polarization. Subtracting a conservative lower bound on |V| with allowances for five noise scales and 8% leakage tightened 16 individual limits but changed no primary result. This comparison assumes the I and V measurements refer to the same unresolved emission. We use I alone for the table.

Run `python limit.py` and `python check.py` here with the [repository requirements](../../requirements.txt). They verify the two public SRSC files, reusing the sibling cache when available, and cross-check the repeated constraints by enumerating every eligible pair. [Star limits](limits.csv) are fractions of the original 3 GHz flux. [Pairs](pairs.csv) list row numbers in radio.dat. For upper-limit rows I is the published limit, and upper is before correcting for attenuation.
