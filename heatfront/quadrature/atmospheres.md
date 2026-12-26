# Does an observed spectrum reverse the predicted sign?

A single blackbody is a poor approximation to the red dwarf. For an independent check we used its [Gaia DR3 sampled spectrum](https://gea.esac.esa.int/data-server/data?ID=1005873614080407296&RELEASE=Gaia+DR3&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=votable&RETRIEVAL_TYPE=XP_SAMPLED&USE_ZIP_ALWAYS=true) from 336 to 1,020 nm. We compared the optical wavelengths of the Doppler modulation and the light missing from one cool patch. With a linear detector response the difference in effective position, in units of the measured displacement of flare light, is

~~~text
q − p = (λdeficit − λboost)/(λstar − λflare).
~~~

The [measured values](astrometry.csv), after approximate orbit subtraction and assuming the previous beaming amplitude, range from −0.402 to −0.106. A different positive beaming amplitude rescales the inferred separation but leaves the sign unchanged.

## Actual TESS passband

With the [mission v2 response](https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv) the [results](spectral.csv) depend on the assumed molecular absorption. Columns below span all tested flare temperatures, patch temperatures and applicable red tails.

| Doppler spectrum | Cool patch deficit | Predicted separation |
|---|---|---:|
| Blackbody | Blackbody | +0.044 to +0.150 |
| PHOENIX | PHOENIX | −0.021 to +0.136 |
| Gaia XP | Fixed opacity with varying continuum | +0.102 to +0.202 |
| Gaia XP | Absolute PHOENIX deficit | −0.243 to −0.055 |
| Gaia XP | Absolute blackbody deficit | −0.364 to −0.230 |

For PHOENIX the disk-integrated deficit from a 3,000 K patch has mean wavelength 818.6 nm against 820.3 nm for Doppler boosting, reversing the expected order. The other two patch temperatures give 825.0 and 831.3 nm. The actual Gaia star has a redder spectrum. Combining an absolute deficit from a bluer model with the observed star is particularly sensitive to this mismatch. The [surface calculation](coverage.md) instead corrects the spectrum while preserving the contrast ratios.

The Gaia-based Doppler semiamplitudes are 3,079–3,159 parts per million. The PHOENIX example gives 2,646. These checks use disk spectra for the single-position comparison. The surface calculation accounts for the viewing geometry of the spots.

## Alternative passband

While the mission archive returned errors we used the [SVO TESS response](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red) as a check. SVO labels it an energy response. We tried both that convention and the tabulated curve directly in a photon counter. The curve differs from the v2 response used by the earlier [tidal work](../../tides/passbands.csv) and retrieved later for the primary test.

* In [these runs](alternate.csv), blackbody predictions range from +0.044 to +0.154. Applying a **fractional** cool-patch deficit to the Gaia red dwarf gives +0.095 to +0.227. The factor 1 − Bλ(Tpatch)/Bλ(3220 K) keeps the molecular opacity pattern fixed. This is inconsistent with the fitted sign.
* Applying an **absolute** Planck deficit to that observed spectrum gives −0.388 to −0.207. This mixed diagnostic compares the deficit of a much bluer model photosphere to a very red empirical Doppler spectrum. Its sign is sensitive to mixing the two models.
* The implied beaming semiamplitude from Gaia ranges from 3,029 to 3,225 parts per million in the light of the binary. The earlier reference was 3,106.

## Methods

We held the TESS fraction of a 6,674 K white dwarf at 3%. We subtracted its continuum from the total spectrum, calculated the response of both stars at opposite velocities, then added their count and first-wavelength-moment differences. The red dwarf speed is 125.877 km/s and the companion's is scaled by 0.27/0.804. For each velocity the filter is sampled at λ/D in the stellar rest wavelength grid, where D is the relativistic Doppler factor. Photon counts are proportional to the integral of D³ λ Fλ(λ) R(λ/D), with one extra factor λ/D for the wavelength moment. The blackbody calculation checks against a temperature derivative.

The red tail uses either a 3,220 K spectrum, a constant or a local power law matched over 990–1,020 nm. Flare spectra are 8,000 and 12,000 K, spot temperatures 2,600, 2,800 and 3,000 K. These calculations vary the assumptions behind a sign prediction. They cannot calibrate how the optics respond at each wavelength.

[Plan](response_plan.md) · [Spectrum acquisition](retrieve.py) · [Band integrals](spectral.py) · [Reproduction](findings.md#reproduce)
