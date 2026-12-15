# Does K-band absorption predict a rise beyond 4.8 μm?

**Prediction made before this analyst opened any D6 measurements of the [85 new stars](../edge/targets.csv).** The LHS 1817 result, the first 20 comparisons and the earlier [absorption study](../absorption/findings.md) were known. Seven of the new stars already contributed K spectra to that work. This holdout concerns their D6 colours only.

The closest available spectrum belongs to **[GJ 1256](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=GJ+1256)**, also LHS 495 and LSPM J2040+1529. It comes first in both the K spectrum and a second catalogue comparison. Its 2.2 μm sodium doublet is weaker than that of LHS 1817 (6.57 versus 8.69 Å). None of the 13 available K spectra has as much CO-like structure as LHS 1817.

| Highest K-band CO coefficients | Gaia DR3 | Coefficient | Rank by K spectral similarity |
|---|---|---:|---:|
| LHS 1817, reference only | 1005873614080407296 | +0.258 | — |
| J2040+1529 | 1810616448010879488 | +0.118 | 1 |
| J1754+0722 | 4475881317196185728 | +0.065 | 4 |
| J1703+5124 | 1412645602995521920 | +0.015 | 3 |

J0559+5834 (Gaia 269066953631488384) ranks second by overall K similarity, seventh in CO. The [full ranking](k_rank.csv) includes the three lowest CO coefficients, J0504+1103, J1631+1733 and J1052+1359.

## One primary test

We predict **a positive rank correlation** between the K coefficient and the DR1 D6 contrast. The sign follows from the earlier model experiment of increasing the strength of CO lines. A linear rescaling of its 12 km/s case spans only **0.17 percentage points** from the weakest to the strongest comparison star. This scale is small compared with the [existing star-to-star scatter](../colour/edge.csv). The experiment cannot reliably predict an absolute D6 colour. In particular we do not predict that GJ 1256 must reach the 3.54% rise of LHS 1817.

1. Use only the 13 K matches that also pass the [original D6 eligibility rules](../edge/protocol.md). Exclude LHS 1817. Freeze all ranks and report missing stars. Require at least eight stars including at least three each of M4V and M5V, and nonconstant contrasts. Otherwise the test is inconclusive.
2. Compute Spearman ρ between `CO` and the unrounded D6 contrast, so greater absorption predicts larger contrast. Randomly permute the contrast ranks **within subtype**, 100,000 times with NumPy seed 1817. Count ρ at least as large as observed and use the plus-one correction. Require positive ρ and a one-sided permutation fraction ≤0.05 for evidence of an association. Calibration, selection and unresolved multiplicity can still violate exchangeability.
3. Also report the median contrast of CO ranks 1–3 minus that of ranks 11–13 if each retains two stars. Report individual D6 values for the three closest K spectra. These are descriptive checks. No replacement stars, other predictors or alternate cuts enter the primary test.

[score.py](score.py) accepts a table of already eligible stars with one string Gaia `id` and one fractional `contrast` per row. Calling `full, summary = compare(eligible)` returns all 13 rows and the test summary. It has been exercised only with artificial contrasts at the time of this forecast.

## What went into the ranks

We matched [13 Newton and 19 Terrien stars](matches.csv), with nine in common. The other 62 have no match in either catalogue. Gaia positions were propagated with linear proper motions. For [Newton et al. 2014](https://doi.org/10.1088/0004-6256/147/1/20) we require a unique match within 2″ at J2000 and agreement in Ks within 0.05 mag. For [Terrien et al. 2015](https://doi.org/10.1088/0067-0049/220/1/16) we search within 10″ at J2000, then require a unique [2MASS](https://doi.org/10.26131/IRSA2) match within 1″ at its measured epoch and agreement within 0.05 mag in J and Ks. GJ 1256 is 3.50″ away using the nominal year 2000, but only 0.15″ away on the survey date.

Use the [MEarth SpeX archive](https://doi.org/10.26131/IRSA635) and the [previous 12 km/s template](../absorption/methods.md). Project the log difference between each stellar spectrum and LHS 1817 on the CO template after removing a quadratic continuum over 2.270–2.400 μm. Add the original LHS 1817 coefficient to put all stars on a common scale. Negative values indicate relatively weak structure. They do not imply emission. The K shape rank instead minimizes the RMS difference of continuum-subtracted log spectra over 2.19–2.40 μm, allowing residual shifts from −50 to +50 km/s. GJ 1256 also ranks first without this adjustment. `Na_proxy` extrapolates the previous sodium relation to M4V and is descriptive only.

The [separate catalogue rank](h_rank.csv) uses the RMS of four differences from LHS 1817. Divide subtype by 0.5 and the Newton metallicity proxy by 0.12 dex. Divide the 1.61 and 1.62 μm CO equivalent width differences by half the 16th-to-84th percentile range among 140 stars within half a subtype of the target. `H_CO` averages just those two standardized line differences. The H and K lines can behave differently. We do not substitute H measurements for K.

Run `python catalogues.py` and `python predict.py` here with the repository requirements. See [catalogue sources](catalogue_sources.csv) and [spectrum hashes](spectra.csv). The [Li et al. CO data](https://exomol.com/data/molecules/CO/12C-16O/Li2015/) underlie the filtered template. Any adaptations of those data in the derived K scores retain the [CC BY-SA 4.0 licence](https://creativecommons.org/licenses/by-sa/4.0/).
