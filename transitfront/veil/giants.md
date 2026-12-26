# Did the infrared light vanish with the optical light?

**KIC 9962694 faded by 0.101 mag in Gaia G near a NEOWISE visit.** Covering the same stellar patches in all bands predicts at least 0.080 mag in W1 and 0.079 in W2 if the giant supplies all the light. The measurements were 0.006 and 0.014 mag. A variable star, dust with a wavelength-dependent opacity, extra infrared light and gaps in coverage all remain possible. Neither giant provides evidence of artificial occultation.

![The light curves of both giants and the difference between the field-corrected infrared losses and the minimum from Gaia](giants.png)

Larger numbers mean deeper fades. The left panels connect infrared visits about six months apart. At right, each vertical line joins the measured visit to its lower bound. Both panels use the correction from twelve nearby stars. The table gives raw values as well.

## Optical predictions

[AS-049](https://doi.org/10.5281/zenodo.25618859) already reported both optical events and the infrared fade of KIC 8633785. Its [giant table](https://github.com/slopdealer/space-dealer-dr4-grey-occultation-giant-and-long-period-ebs/blob/985cb8070a4b6ca618cfa2d99cb5058426da3dde/tables/table1_multiyear_dimming_giants.csv) left the infrared measurements of KIC 9962694 blank. We registered [the second target](giant.md) in `c89f055` and saved [per-transit infrared bounds](giant_gaia.csv) in `5f683ad` before measuring its NEOWISE light curve. The [first target](direct.md) checks our earlier [figure readings](findings.md#kic-8633785) against the underlying observations. It uses the same event and instruments.

The [geometric bound](findings.md#the-geometric-limit) allows any arrangement of opaque material on a steady photosphere. We use 4,096 annuli, the 4,250–5,250 K giant grid and Kepler and Spitzer filters as proxies for G, W1 and W2. A separate [continuous bound](continuous.py) agreed within 0.000001 mag for every matched depth and every calibration shift tested. Each visit uses median G within 91.3 days either side. Measurements are magnitude changes relative to the median before 2018 for the first giant and before 2019 for the second.

| KIC | Approx. MJD | G | W1 minimum | W1 raw / corrected | W2 minimum | W2 raw / corrected |
|---|---:|---:|---:|---:|---:|---:|
| 8633785 | 58406 | 0.196 | 0.156 | 0.102 / 0.085 | 0.152 | 0.077 / 0.074 |
| 8633785 | 58609 | 0.203 | 0.162 | 0.068 / 0.056 | 0.158 | 0.078 / 0.069 |
| 8633785 | 58773 | 0.191 | 0.152 | 0.070 / 0.064 | 0.149 | 0.062 / 0.048 |
| 9962694 | 58613 | 0.029 | 0.023 | −0.005 / −0.008 | 0.022 | 0.024 / 0.000 |
| 9962694 | 58777 | 0.101 | 0.080 | 0.006 / −0.002 | 0.079 | 0.014 / −0.008 |

* **KIC 9962694.** Seven G transits contributed to the deeper match. The closest bracketing values were 0.118 and 0.109 mag about 16 days before and after the visit. There were 11 clean W1 and 16 W2 exposures. Even allowing G to be 0.02 mag shallower and each infrared band 0.02 mag deeper leaves [raw deficits](depths.csv) of 0.038 and 0.030 mag. Splitting the comparison stars by distance gives corrected depths between −0.010 and 0.000 in both bands. The shallower match is inconclusive. A [later visit](visits.csv) near MJD 58977 faded by 0.020 and 0.022 mag after correction, with no matching G transit. After MJD 59250 the corrected median offsets were −0.002 and 0.004 mag.
* **KIC 8633785.** Only four reference stars met the original brightness criterion. The primary comparison therefore uses raw measurements. For the secondary check we widened the interval from one magnitude to 1.5 before comparing visits. The infrared shortfall survives the same 0.02 mag shifts at all three visits. If dilution alone explains the discrepancy, the largest required steady fractions across visits are 56% of baseline W1 and 57% of W2 using raw depths. Halo flags leave just 4, 4 and 5 clean W1 measurements. Including lower-case `h` gives corrected depths of 0.044, 0.061 and 0.073. W2 has 24, 21 and 23 clean measurements.
* **Sensitivity.** Adding each giant's predicted infrared loss at the deepest match to [quiet visits](power.csv) exceeded the quiet 90th percentile in 13/13 and 17/17 trials per band respectively for KIC 8633785 and 9962694. Before injection the raw counts were 2/13 in both bands and 2/17 and 1/17 in W1 and W2. These visits are reused. The check gauges the size of the prediction relative to actual variability.
* **Simultaneous colors.** Of 85 and 80 good Gaia transits, 27 and 5 had G fading of at least 0.05 mag in the chosen windows and usable colors. At the median RP loss the measured [median BP losses](bp.csv) exceeded a Johnson B and I proxy bound by 0.026 and 0.010 mag. Both discrepancies disappear with the same shifts. The allowance is a stress test. It gives no confidence level.

## Did a neighbor shift the centroid?

A constant infrared neighbor at separation s supplying half of the total baseline light would move the ideal center of light toward itself by 0.0382 s during a combined 0.08 mag fade. We fixed a [directional check](centroid.md) for KIC 8633785 in `2ecfada` after measuring the depths and before examining visit centroids. We used NEOWISE catalog positions with good W2, separated the two annual observing seasons and fitted the same eclipse window after removing a linear trend and the local reference motion.

The two [east and north shifts](centroid.csv) were **(+12, −16) and (−14, +16) milliarcseconds**. They point in opposite directions. Of 110 cyclic alignments, 109 scored at least as well. The score stayed negative without local corrections and after excluding W1 halo flags. This fails the same-direction prediction.

We recovered [injected rigid shifts](motion.csv) in 0, 4 and 16 of 16 directions for separations of 0.3, 1 and 3 arcsec. These are idealized displacements added to measured visits. Source detection, deblending and profile fitting could all change at large separations. A close blend or unresolved emission around the giant remains viable. Scan direction, parallax and nonuniform fading could also alter the fitted shifts.

## Reproduce

Run from `transitfront/` with the project requirements. The downloader compares SHA-256 values for the Gaia binary table payload and sorted IRSA records, omitting generated headers. The [first](direct_files.csv) and [second](giant_files.csv) manifests count accepted Gaia transits, selected AllWISE comparisons and NEOWISE cone matches before photometric cuts. The tables use `direct` for KIC 8633785 and `giant` for KIC 9962694. Star 0 in the centroid table is the target. Subtract one from the other star numbers to locate them in the [field list](direct_field.csv).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python veil/archive.py
python veil/raw.py
python veil/raw.py --second
python veil/giant.py
python veil/reduce.py
python veil/centroid.py
python veil/giant_plot.py
python veil/test_direct.py
```
