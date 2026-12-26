# How red can an opaque screen make an eclipse?

**Limb darkening alone struggles to explain two published color changes.** At the reported peak depths of KIC 8633785, even the most favorable screen needs at least 41% of the baseline W1 light to come from an unocculted component. In J181254.05−192612.1 (J1812), a calibration and timing allowance can change the conclusion. Dusty edges, scattered light, unresolved companions or survey differences remain ordinary explanations. Neither case points to engineering.

A [direct archive check](giants.md) now measures the same event from Gaia and NEOWISE, tests for motion of the infrared centroid and predicts the infrared depths of a second giant, KIC 9962694.

![Infrared depth against the optical lower bound and optical reddening against the gray upper bound](colors.png)

The left panel uses approximate readings of a published plot. The right uses ZTF observations up to two hours apart. Its error bars use the quoted errors in the two bands and omit shared calibration uncertainty. The axes share the r measurement.

## The geometric limit

We fixed the [plan and sources](plan.md) in `ca8f3ad`. Both events, the reported colors and the suggestion of a disk eclipse were already public. The new question concerns **all possible silhouettes** on a limb-darkened photosphere. The mask can cover any fraction of any annulus and change freely at every date. It must block the same fraction there in each band.

To remove the least infrared light for a given optical loss, cover the stellar patches with the lowest local infrared-to-optical intensity first. Reverse the order to maximize the loss. We used 4,096 equal-area annuli. A separate [continuous bound](refine.md) integrates polynomials over all radii. Its difference from the numerical envelope was below 0.000001 mag on the [checked inputs](continuous.csv). Uncertainty about the stellar atmosphere and passbands is much larger. The calculations assume a spherical, steady photosphere and use ATLAS proxy filters.

## KIC 8633785

For an optical fade of 0.22 mag, the [minimum infrared depth](kic.csv) is 0.175 mag using Kepler and Spitzer 3.6 μm as G and W1 proxies. For the reported 0.10 mag W1 depth this implies ≥41% steady dilution, from 1 minus the observed fractional loss divided by the minimum stellar loss. A bluer Johnson B proxy against a uniform infrared disk still needs 31%. Blending in the broad infrared beam could supply unocculted light. The measurements at maximum depth need not be simultaneous.

We froze the [predictions](forecast.md) in `43b1c79` before reading [AS-049 Figure 1](https://github.com/slopdealer/space-dealer-dr4-grey-occultation-giant-and-long-period-ebs/blob/985cb8070a4b6ca618cfa2d99cb5058426da3dde/figures/fig1_kic8633785_decade.png). For three of four infrared visits in the chosen interval the figure has optical symbols within a quarter year.

| Approximate MJD | Median G fade | W1 observed / minimum | W2 observed / minimum |
|---:|---:|---:|---:|
| 58,406 | 0.179 | 0.102 / 0.143 | 0.103 / 0.140 |
| 58,608 | 0.201 | 0.074 / 0.160 | 0.080 / 0.157 |
| 58,772 | 0.192 | 0.079 / 0.153 | 0.059 / 0.149 |

These are [rough magnitude offsets](epoch.csv). We recorded [marker centers](positions.csv) by hand and checked for the corresponding pixels in the original PNG. Overlapping Gaia points can merge, the first pair of infrared symbols overlaps, and the time windows share some optical data. Moving each band 0.02 mag toward agreement leaves discrepancies of only 0.001–0.005 mag at the first visit and 0.038–0.054 mag at the other two. Choosing the shallowest nearby optical point removes the first discrepancy. Raw simultaneous measurements would be preferable.

## J1812

We used [archived PS1 and ZTF measurements](https://github.com/macrogrants/skydex/blob/f205d7195f75d4dc7d2f4ef040277e73ab3c698f/findings/code/j1812-1926-decade-opaque-occultation/photometry.csv). The 2018 median r magnitude implies that steady light contributes at most 2.16% of the original r flux on the nominal calibration. We therefore increased the measured fractional r loss by dividing it by 0.9784, then maximized g loss over all masks and 360 model profiles. We froze [30 predictions](forecast.csv) before testing individual g measurements.

* Of 16 eligible [monthly bins](test.csv), 11 showed more g fading than allowed. Two still did after moving the baseline and bin medians by 0.10 and 0.05 mag per band in favor of a screen. The largest apparent discrepancy, 1.57 mag, had a 17.5-day separation amid rapid changes. The single eligible [i to r check](i_check.csv) stayed within its limit.
* Of 38 [one-day pairs](pairs.csv), 34 exceeded the nominal limit and six survived those shifts. In the [two-hour subset](quick.csv) 26/28 exceeded the nominal limit and three survived those shifts. Allowing three quoted errors plus 0.10 mag per baseline removed all individual violations.
* A retrospective [shared calibration test](shared.md) holds both baselines and both constant blends fixed across all 28 pairs. None of the 360 profiles satisfied its necessary inequalities with two quoted errors of freedom per observation. Adding 0.02 mag each admitted 74 profiles. Adding 0.05 admitted 350. With three errors plus 0.02 mag all 360 passed the [relaxed constraints](shared.csv). Passing cannot prove an eclipse model. [Generated gray masks](generated.csv) passed the outer check. A selective dust law with g fading 1.3 times r failed without measurement slack and passed with two errors plus 0.02 mag.

These are selected case studies. The comparisons are sensitive to nonsimultaneous measurements and PS1, ZTF and proxy-filter differences. A partially transparent disk with color-dependent extinction can depart from the bound, even if its core is opaque. No population limit or statistical significance is inferred.

## Corrected observations of J1812

After the first test we found a [December 24 correction](https://github.com/macrogrants/skydex/blob/f205d7195f75d4dc7d2f4ef040277e73ab3c698f/findings/followups/j1812-1926-decade-opaque-occultation/mid-infrared-fade-and-2011-dip.md). The initial four infrared visits ended before the fade. Difference images show an infrared eclipse too, and PS1 caught a 2011 dip. The object is a candidate young star with a disk. These are public preliminary reports.

* [Excluding 2011 and replacing the 2018 anchor](audit.csv) with the corrected ZTF stack moved the PS1 g and r baselines by 0.0015 and 0.005 mag. The 26/28 count persisted. The two-error check with 0.02 mag extra admitted 86 profiles after both changes.
* The two infrared bands see almost identical stellar profiles. A common mask can change the fraction of light blocked between these bands by at most 0.0116 across 180 model pairs. We used the [W1 recovery relative to five bright and three dim visits](update.md) to [predict late W2](w2_forecast.csv) in `050b7b4` before checking those points. [Both predictions](w2.csv) agreed within one propagated noise scale, but that scale was about 38% of the entire W2 contrast. Adding half a recovery amplitude in either direction was detected in only 29–30% of [16,384 simulated pairs](w2_noise.csv) per case. This agreement has little diagnostic power.

A later OpenAlex check recovered the [coefficient paper](https://doi.org/10.1051/0004-6361/201116451) and the related [Gaia17bpp eclipse](https://doi.org/10.3847/1538-4357/aceda7). Searches by the two exact target names returned no records. We subsequently found a [correction to J1812](update.md) in the source repository and tested its effect.

## Reproduce

From `transitfront/`, using the project requirements and the committed figure readings, run the following. The downloader checks the [pinned files](files.csv) by SHA-256 and Git blob ID.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python veil/archive.py
python veil/forecast.py
python veil/digitize.py
python veil/validate.py
python veil/quick.py
python veil/continuous.py
python veil/shared.py
python veil/plot.py
python veil/test_veil.py
python veil/audit.py
python veil/transfer.py
python veil/infrared.py
```
