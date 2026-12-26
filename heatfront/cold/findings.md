# How bright could cold hardware look at 3 GHz?

**A sparse 5–28 K thermal shell would be invisible here.** Around LHS 1817 an exposed uniform shell intercepting 0.01% of the starlight adds at most 0.19–0.21 µJy to the fitted 3 GHz peaks. The local noise is 130–170 µJy. Even an extraordinarily bright shell could hide in the [image test](#a-direct-image-test). A large cold contribution would be easier to test in the submillimetre.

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

[Forecasts](forecast.csv) give Jy, W and minimum disk diameter in arcseconds. Columns ending in 3 or 4 use the respective radio normalization in GHz. Sky positions are approximate centers of the Gaia source identifier cells. An independent [Planck catalog](https://doi.org/10.1051/0004-6361/201526914) and map comparison remains open. The archive returned HTTP 503. We infer no sky nondetection from the forecast.

## Reproduce

In the [project environment](../../requirements.txt), run `python forecast.py`, `python environment.py`, `python geometry.py` and `python shell.py`. These use [transcribed inputs](stars.csv), [beam parameters](beams.csv) and [response moments](response.csv). To regenerate the latter and check the actual images, run `python retrieve.py` first in [radio](../radio/), then here run `python geometry.py`, `python shell.py --maps`, `python witness.py` and `python wings.py`.
