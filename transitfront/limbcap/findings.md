# δ Cephei expands past each proposed edge

An opening held fixed in front of this pulsating star would hide the outer disk near maximum radius. We tested whether its **apparent diameter stops growing while its gas keeps moving**. Each of three proposed edges worsened the angular fit. The least disfavored threshold also worsened a separate K photometric fit and a later Spitzer check.

## Geometry and measurements

We used [archived observations](https://github.com/amerand/SPIPS3/blob/946416f3093c7d77f06e5e225a8884a21b6fc45b/delta_cep_data.py) of a well-observed pulsator. We fixed the [primary protocol](plan.md) in `e31110e`. We integrated 91 Bersier et al. velocities and fitted 18 Andrievsky et al. temperatures, recording [the resulting curves](prediction.csv) in `70e5e4d` before testing diameters. Dropping one spectroscopy night changed the inferred displacement by at most 1.5% of the excursion or temperature by 45 K [on the sampled grid](leave_one.csv).

The fitted ordinary angular diameter at a 250 m baseline ran from 1.379 to 1.529 milliarcseconds. A screen admitting 85% of that **excursion** would hide about 1.5% of the radius at maximum expansion. The test allows the fitted gradient to change in the clipped model. It compares weighted residual sums after limiting the weight of each night.

![Direct and photometric measurements against displacement](edge.png)

The angular measurements are adjusted to 250 m using the ordinary model. Bars show individual errors after flooring, before night weighting. The K radius proxy divides observed flux by blackbody surface brightness at the predicted temperature and takes the square root.

| Probe | Measurements / nights | Nights above 85% | Ordinary loss | Loss with edge at 85% | Upper rank |
|---|---:|---:|---:|---:|---:|
| [FLUOR diameter](diam.csv) | 67 / 20 | 9 | 38.77 | 42.79 | 0.192 |
| [Barnes et al. K](k.csv) | 27 / 26 | 11 | 48.11 | 57.74 | 0.391 |
| [Monson et al. Spitzer 3.6 μm](infrared.csv) | 24 / 22 | 8 | 57.72 | 81.01 | 0.557 |

Lower loss is better. FLUOR losses at 55% and 70% were 113.94 and 71.16. We fixed the 85% choice in `a431dac` before examining K, then added the [Spitzer prediction](infrared.md) in `308b4b1`. Only 85% was scored for confirmation. Upper ranks compare fit improvement against 65,535 ordinary residual draws with one sign per night. FLUOR recalculates the best of three thresholds in each draw. We required positive improvements and ranks ≤0.01 in FLUOR and ≤0.05 in K. Neither passed.

## Checks and sensitivity

* [Controls](controls.csv) retained the negative gain in each primary channel after removing any single night, changing harmonic order, switching published clocks or introducing ±0.02 cycles of displacement lag. A quadratic term improved the ordinary loss by just 0.13 and 0.29. The absolute fit depends on phase. A −0.02 cycle shift reduced the K loss to 18.08 and Spitzer loss to 12.04. J, H and Spitzer 4.5 μm also disfavored clipping. The paired bands share observing dates.
* Omitting the baseline nuisance term gave **positive** FLUOR gain of 2.29 but increased ordinary loss to 99.45. A baseline-dependent size bias such as circumstellar emission can mimic a weak edge. The photometric failures remain.
* [Paired simulations](recovery.csv) with fixed residual amplitudes and independent night signs passed both primary cuts in 1/4,096 ordinary draws. For edges at 55%, 70% and 85%, the simple model gave 3,853, 3,798 and 2,598 joint passes per 4,096. Including [limb darkening, velocity projection and baseline visibility](physics.md) gave 3,533, 3,590 and 2,168. Of these, 3,128, 2,812 and 2,101 also selected the right threshold. The supplementary single 3.6 μm check passed in 90/4,096 ordinary draws and 3,938/4,096 simple 85% edge draws.

The three probes come from different campaigns for one star, with a shared published clock and prior joint modeling. The draws condition on fitted ramps, temperature and residual sizes. Atmospheric shocks, phase-dependent projection, orbital motion, calibration errors and temperature lags can violate those assumptions. These checks address a centered stable screen in this narrow model. They give no population bound.

A later OpenAlex and Crossref check recovered the [SPIPS paper](https://doi.org/10.1051/0004-6361/201525954) and [resolved structure around δ Cephei](https://doi.org/10.1051/0004-6361/201528005). Phase-dependent atmosphere and circumstellar emission are relevant to the baseline control. The original prediction remains unchanged.

## Reproduce

From `transitfront/` with the repository requirements, run the following. The downloader checks the pinned SHA-256 and parses the public data as literals.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python limbcap/archive.py
python limbcap/train.py
python limbcap/scan.py
python limbcap/scan.py --photometry
python limbcap/recovery.py
python limbcap/diagnostics.py
python limbcap/infrared.py
python limbcap/test_limb.py
```
