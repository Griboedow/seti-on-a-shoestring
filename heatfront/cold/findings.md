# How bright could cold hardware look at 3 GHz?

**A sparse 5–28 K thermal shell would be invisible here.** Around LHS 1817 an exposed uniform shell intercepting 0.01% of the starlight adds at most 0.19–0.21 µJy to the fitted 3 GHz peaks. The local noise is 130–170 µJy. Even an extraordinarily bright shell could hide in the [image test](#a-direct-image-test). At a much larger scale, [Planck tests](#what-planck-sees) a constant cold contribution to half the radio light in 20 of 50 cases. No star shows a five-scale excess in either map.

[Garrett](https://arxiv.org/abs/2608.31153) proposes cold computation at large stellar distances. We [asked](plan.md) whether a substantial part of an actual stellar radio source could be the thermal tail of such radiators. The radio emission could instead come from ordinary magnetic activity.

## A direct image test

At 16.28 pc a projected radius of 2″ is 32.56 au. Small black spheres in starlight there would equilibrate near 14.7 K. A uniform, thin spherical distribution of these emitters gives close to the largest fitted radio amplitude per watt in our model. At this size **1 mJy integrated** supplies about 0.5 mJy fitted.

We [fixed that profile](wings_plan.md) before measuring its flux. In the [VLASS images](../radio/images.csv) we allowed a variable unresolved source with two position derivatives plus a sky plane inside 8″. We convolved the projected shell with each restoring beam. At the moving stellar position the [mean over 2020, 2023 and 2025](wings.csv) was **0.15 ± 0.27 mJy** versus **0.05 ± 0.24 mJy** replacing the first two reductions with Single Epoch. They share observations. The bright 2017 visit alone gave 0.59 ± 0.42 mJy. Errors represent scatter at 700 jointly shifted positions.

The images **neither detect nor rule out** this 1 mJy profile. Injecting it cleared four noise scales at 270/700 positions, or 379/700 under the alternate reductions. At 75% response the numbers fell to 59 and 118. At the 0.01% energy fraction neither recovered any. A point-width error of up to 10% and 0.5″ centering offsets can leak about −0.51 to +0.96 mJy into the primary mean. Ten real comparison peaks gave a median shell response of 25% of peak, including possible intrinsic extension. These are checks on restored images. Interferometric filtering could attenuate diffuse light.

## What the energy budget permits

Three different assumptions about **0.50 mJy** lead to different requirements.

| Interpretation at 3 GHz | Minimum fraction of the binary's light |
|---|---:|
| Integrated thermal flux, any 5–28 K mixture | 0.82% |
| Fitted amplitude, arbitrary arrangement under the 2023 Quick Look beam | 8.00% |
| Fitted amplitude, starlight-powered uniform shells in the same beam | 26.3% formally |

* For the [integrated case](lhs.csv), a 5 K emitter needs 2.59 × 10²² W and at least 6.56″ equivalent disk diameter. At 28 K the requirements are 2.52 × 10²⁴ W and 1.97″. Adopt 0.008 solar luminosities for the M dwarf and a 0.60 solar mass, log g = 8, 6,300 K white dwarf following [the stellar models](../../ring/findings.md). The reference luminosity is 3.15 × 10²⁴ W.
* An [additional radiation field](environment.csv) heating a grey absorber to 4 K would lower the stellar contribution in the 5 K example to 0.53%. This keeps the same microwave contrast and treats the additional heat as incident outside the measured bands. A 5 K spherical installation needs 8.0 × 10²⁶ m² of emitting surface, equivalent to 0.13 Earth masses at an illustrative 1 g/m².
* The [finite-beam bound](geometry.md) uses the fitted response, Planck surface brightness and Hölder's inequality. At 4 GHz the 8.00% bound drops to 1.63%. These examples treat all net power above the 2.7255 K background as stellar.
* For [uniform shells](shell_plan.md) we integrated the fitted response over viewing directions for each temperature. [The strongest response](shell.csv) is near 14–15 K. A nonnegative mixture cannot deliver more per watt than that maximum. At 5 K the radius is about 18″. The local sky fit removes nearly all its contribution and can even make it slightly negative. Doubling angular and temperature resolution changed the inferred fractional requirement by less than 10⁻⁴ relative. At the large formal fractions in the table optical thinness, unimpeded heating and negligible mutual shadowing become suspect. The sparse case is the meaningful sensitivity estimate.

## Submillimetre prediction

Take the 50 stellar associations in [Croft's Table 2](https://arxiv.org/abs/2611.31943). Keep the known background object separate. For half the epoch-1 integrated flux from a constant cold component, except **0.50 mJy** for the variable LHS 1817, the predicted lower floors span **0.73–9.20 Jy at 545 GHz** and **1.22–15.51 Jy at 353 GHz**. LHS 1817 alone needs **1.01 and 1.70 Jy** respectively. Using 4 GHz for its normalization drops these to 0.57 and 0.96 Jy. These are monochromatic values before bandpass or spatial filtering.

Let ΔB be Planck radiance minus the 2.7255 K background. For a common grey opacity and isotropic emission the flux ratio for each temperature is ΔB(high)/ΔB(radio). It increases with temperature. The ratio of the two temperature derivatives increases, and the ratio of differences is a positive weighted mean of those derivative ratios from the background up to the emitter temperature. A mixture therefore cannot beat the 5 K floor. The [calculation](forecast.py) also checks monotonicity on a 0.001 K grid. A narrow spectrum, a nongrey emissivity, different activity between epochs or foreground absorption could break the comparison.

[Forecasts](forecast.csv) give Jy, W and minimum disk diameter in arcseconds. Columns ending in 3 or 4 use the respective radio normalization in GHz. Sky positions are approximate centers of the Gaia source identifier cells. The [map positions](centers.csv) use [radio-star catalog](https://zenodo.org/records/23875628) coordinates propagated to 2011 in 45 of 51 cases, including the known background association.

## What Planck sees

**20 of 50** test emitters predict more light in both bands than the local maps allow under our [screening rule](map_plan.md). Five more meet the flux cuts but fail the recovery test. Using 4 GHz for normalization leaves 11 of 50. These are counts of testable scenarios. Survey selection, foreground structure and shared modeling errors preclude a population inference.

![Two-band upper envelopes relative to forecast and the difference between fitted and total flux at LHS 1817](brightness.png)

* At LHS 1817 the [map envelopes](map_fits.csv) are 2.90 and 1.04 Jy. The first is too high to test a 0.50 mJy **total** component in both bands. Injecting three quarters of its predicted minimum cleared threshold in 0 of 900 trials at 545 and 900 of 900 at 353. These trials share 100 sky positions.
* A contribution of 0.50 mJy **fitted** in the 2023 Quick Look beam costs more. Its [bandpass-adjusted](secondary.csv) lower bounds are 4.51 and 3.69 Jy versus envelopes of 2.70 and 1.02 Jy. Both bands recovered 900/900. The two-band tension disappears at 4 GHz or with [50% attenuation](half.csv), where 545 GHz recovery drops to 93.6%. This model assumes compact emission under the Planck beam, a Gaussian VLASS response and steady emission across the two missions.
* The [PCCS2 and PCCS2E](https://doi.org/10.1051/0004-6361/201526914) catalogs give two matches at 545 and one at 353 within 5′, against [local expectations](crossmatch.csv) of 1.13 and 0.81 from the 30–90′ annuli of all 51 fields. All are in the supplementary catalog. CD−38 11343B and RZ Cas are 3.0′ and 4.0′ from 545 GHz detections, and RZ Cas is 4.3′ from a 353 GHz source. Both lie in bright structured fields. RZ Cas reaches just 3.3 local scales at 545. LHS 1817 has no catalog entry within a degree in either band.
* At the known background association the 545 GHz amplitude reaches 5.3 scales and 353 reaches 4.5. Across the 5,000 stellar comparison positions, 38 and 34 pass five scales in the two bands. Structured backgrounds give long tails. The five-scale cut has no Gaussian probability interpretation.

### Response checks

Fit the [PR3 maps](https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/) inside 12′ using a 5′ Gaussian and a sky plane. Use the maximum of nine amplitudes at each position, the center and eight offsets on a 1′ circle. For the upper envelope add five times 1.4826 times the median absolute deviation of the corresponding maxima 30–75′ away, clip below zero and divide by 0.75. Inject 75% of each predicted floor at the comparison positions with the same offsets. Require at least 95% recovery and a forecast above this envelope in each band.

The [instrument check](response_plan.md) uses [HFI spectral response](https://arxiv.org/abs/1303.5070v2) and the [mission instrument model](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/). It gives [conversion factors](conversion.csv) of 0.971 and 1.020 at 5 K, replaces the template widths, clips the estimate at zero before adding noise and rotates off-center injections by 22.5°. The same 20 cases pass at 3 GHz. Allowing 50% attenuation leaves 15.

The five original comparison sources above 2 Jy in both bands clear five scales, but the ratio to catalog detection flux varies from 0.51 to 3.21. Four have fitted widths above 7′ at 545. In an [additional check](calibration_plan.md) on sources selected for compactness and agreement of two catalog estimates, [measured to catalog PSF flux ratios](checks.csv) range from 0.89 to 1.38 in 17 comparisons at 545 and 0.94 to 1.16 in 16 at 353. The medians are 1.02 and 1.01. The maps and catalog share Planck observations. Spatially extended, variable or confused sources can behave differently.

## Reproduce

In the [project environment](../../requirements.txt), run `python forecast.py`, `python environment.py`, `python geometry.py` and `python shell.py`. These use [transcribed inputs](stars.csv), [beam parameters](beams.csv) and [response moments](response.csv). To regenerate the latter and check the actual images, run `python retrieve.py` first in [radio](../radio/), then here run `python geometry.py`, `python shell.py --maps`, `python witness.py` and `python wings.py`.

For the submillimetre comparison, run the following from this folder. [VizieR](https://doi.org/10.26093/cds/vizier.35940026) serves the Planck catalog. Map scripts cache byte ranges from IRSA and verify the assembled pixels by SHA-256. The primary maps need about 117 MB in total and the extra position checks about 5 MB.

~~~sh
python catalogs.py
python mapdata.py
python mapfit.py
python passbands.py
python calibration.py
python figure.py
~~~
