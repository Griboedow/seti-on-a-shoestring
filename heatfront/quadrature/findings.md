# LHS 1817 needs more than a single fixed response

The center of the optical light varies out of phase with brightness. A fixed source varying at one color misses this component in **four of five TESS visits**. Motion of the binary on the sky is too small to explain it. The simple prediction for one blackbody spot plus Doppler modulation also fails. Two cool patch temperatures can reproduce the sign and amplitude along the camera direction in all five visits. This is compatible with ordinary activity.

![Measured quadratures, contribution from sky motion and spot mixtures for three spectral models](quadrature.png)

## What changes phase?

We used the [spectroscopic clock](../../epoch/findings.md). Call the orbital cosine and sine coefficients C and S in aperture flux, U and V in its first moment. The first moment is flux times centroid along the [camera direction independently checked at three other stars](../transfer/findings.md). The earlier study used the component parallel to the light curve, (CU + SV)/(C² + S²). Our [prediction](plan.md) concerns the component at right angles to it in phase,

~~~text
H = (C V − S U)/(C² + S²).
~~~

A source with a fixed effective position p gives U = p C and V = p S. H must be zero, even if a constant neighbor contributes much of the mean flux. Shifting the origin on the detector or changing the zero of orbital phase leaves H unchanged.

| Sector | C, % | S, % | H, thousandths of a pixel | 99% interval | From sky motion |
|---|---:|---:|---:|---:|---:|
| 19 | +0.970 | +0.210 | −7.26 | −10.20 to −4.43 | −1.24 |
| 20 | +0.938 | +0.278 | −3.74 | −10.12 to +1.83 | +1.43 |
| 59 | −0.537 | +0.638 | +13.30 | +7.51 to +17.40 | +1.85 |
| 60 | −0.506 | +0.559 | +15.36 | +8.99 to +22.49 | −0.15 |
| 73 | −0.462 | +0.386 | +22.93 | +1.51 to +38.94 | +2.23 |

The [intervals](quadratures.csv) use 20,000 resamples of two-day blocks, with 1% nominal error per visit across five visits. They capture short-term variations under block exchangeability. The small number of blocks and persistent detector effects limit calibration. The perpendicular component excludes zero in one visit, sector 19. Removing pointing corrections reduces the [count](averages.csv) along the predicted direction from four to two. Adding third and fourth harmonics retains four. Every sign along the predicted direction survives [changes](controls.csv) of block length, stricter clipping, extra background terms and deleting any single block. An imposed single-position signal returns zero to numerical precision.

## Could this be a moving source?

We [projected](response_plan.md) the [Gaia orbit](../../wobble/findings.md) through each detector. Refitting the visit equations at the updated clock gives cosine (−0.028, −0.328) and sine (+0.371, −0.033) mas east and north. The [white dwarf contribution](../../photocentre/findings.md) changes the effective orbit size by an estimated factor 1.063 from Gaia G to TESS. We multiply by the header target fraction and assume unit centroid response. [Subtracting this motion](astrometry.csv) leaves all five signs intact. Even doubling the response to a 0.5 mas semimajor axis at arbitrary orientation gives |H| below the observed central values in four visits.

## Could ordinary contamination give these shifts?

We [added](field_plan.md) the two observed LHS flux harmonics to 20 [bright TESS fields](../../shutterloss/plan.md) in the same sectors 59, 60 and 73. We aligned their spacecraft times with LHS 1817. A single fixed position gave |H| at least as large as at LHS 1817 in [one of 20 tests](field.csv), whether injected at the field center or 0.1 pixel away. The sign was opposite. Planting the LHS phase shift gave the right sign at ≥50% amplitude in 19 fields. The stars are brighter, some on other cameras. This check targets shared timing effects.

The [exception](control_star.csv), TIC 149833117 in sector 60, has a poorly defined camera direction and a larger excursion perpendicular to it. Its flux peaks at 3.286 cycles/day, near the binary's 3.227. Fitting this signal and three overtones independently in each two-day block reduces |H| from 0.0189 to 0.0057 pixel and the perpendicular shift from 0.0377 to 0.0002.

* At LHS 1817 we [searched](blend_plan.md) for a second clock between one cycle per visit and 0.3 cycles/day away from the fundamental, fitting each extra frequency and its three overtones coherently across each visit. The best [photometric fits](nearby.csv) reduced squared error by 0.9–2.9%. No trial reversed any H. Even optimizing each frequency for the smallest |H| left 48–95% of the original amplitude. Closer or evolving signals remain possible.
* With two achromatic variable sources, the vector H has to lie along their separation. After subtracting the Gaia orbit, a line between 102° and 112° east of north can cross all five [99% error disks](blend.csv). Omitting the orbit leaves only four compatible. A common direction remains possible, even before allowing for the binary's proper motion and changes in the aperture.

## Why the Doppler prediction failed

A second component of sine amplitude B at effective position q gives H = CB(q − p)/(C² + S²). Adopt B = 0.003106 times the target fraction from the [tidal calculation](../../tides/methods.md). Interpreting H entirely this way would take **q − p < 0 in all five visits**, averaging −0.052 pixel before correcting for the orbit. A 0.05 pixel positive separation injected in the sine moment clears the 99% noise window in 23–100% of trials per sector under resampled block errors.

For blackbodies a velocity boost is a temperature change. Its derivative at 3,220 K favors shorter wavelengths than the deficit from a cooler patch. This ordering holds through any common nonnegative passband. The ratio of temperature derivatives at a shorter and longer wavelength increases with temperature, since x coth x increases for x > 0. The deficit integrates those derivatives up to 3,220 K. A monotone position response favoring short wavelengths in the flare direction then implies q − p ≥ 0. [Flat-band examples](planck.csv) from 600 to 1,000 nm give +5% to +16% of the flare displacement if the second cosine has the photospheric color. **Real molecular spectra and detector dispersion can violate these assumptions.**

The [measured Gaia spectrum](atmospheres.md) gives the same positive sign if the patch maintains the molecular absorption pattern of the red dwarf. The PHOENIX atmosphere can reverse it for a 3,000 K patch. The sign alone cannot identify the temperature.

## An ordinary counterexample

A [two-temperature construction](mixture_plan.md) can cancel part of the brightness modulation while retaining a different color. Take two cool patch populations on a rotating 3,220 K sphere. Their 2,600 and 3,000 K local fractional coverages are aⱼ + uⱼ·n, with n the local normal and uⱼ an equatorial vector. Lambertian disk averaging multiplies each longitudinal sinusoid by (2/3) sin i, with inclination i = 31.32°. Solve the two flux and two moment equations for the four vector components. The scale comes from the same visit's measured displacement between the double wave and flare light. We assume a linear relation to mean photon wavelength and 8,000 or 12,000 K flares.

* With [independent maps](mixtures.csv), mean coverage ranges from 14% to 44%. Keeping the mean coverage of each temperature [fixed across all visits](common.csv) takes 35.6% or 44.7% in the examples with the Doppler response recalculated from the mean spotted spectrum. Local coverage stays below 67% everywhere. Using the original B instead changes these means by less than 0.3 percentage points.
* The implied effective temperatures are 3,121 and 3,093 K. At fixed bolometric luminosity relative to 0.29 solar radii at 3,220 K these require 0.309 and 0.314 solar radii. Compare [published estimates](https://arxiv.org/pdf/2607.11320#page=5) and the [rotation-based radius](../../tides/findings.md) of 0.329 ± 0.015 solar radii.
* This fits the camera-aligned first harmonic only. It fixes a reference color for the double wave and neglects limb darkening, surface evolution during visits, higher-order velocity products and nonlinear color response. The coverage is illustrative. The data cannot determine patch temperatures, demonstrate a Doppler origin or locate a companion this way.

An [atmospheric calculation](coverage.md) includes molecular absorption, limb darkening and the actual TESS passband. The models fit all five visits with 19–23% mean coverage. Matching the mean spectrum to Gaia gives examples requiring 31–36%. The [pixel test](../pixels/findings.md) checks image shapes excluded from this calculation. A single pattern misses substantial structure outside the aperture.

## Reproduce

After [extracting the TESS data](../flares/findings.md#how-to-check), run the following in the [project environment](../../requirements.txt).

The field checks reuse versioned light curves in the local shutter study cache or retrieve them from the public TESS archive. The spectrum and atmosphere calculations fetch the [Gaia spectrum, TESS response](../../tides/models.csv) and [cooler models](../../tides/cool_models.csv). They check the original file digests or, for Gaia and SVO, the numerical arrays.

~~~sh
python measure.py
python colours.py
python controls.py
python field.py
python control_star.py
python blend.py
python mixture.py
python common.py
python retrieve.py
python retrieve.py --phoenix
python spectral.py --phoenix
python coverage.py --phoenix
python robustness.py
python alternate.py
python figure.py
~~~
