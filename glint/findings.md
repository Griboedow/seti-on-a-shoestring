# A phase prediction for reflected light from π Mensae c

**Neither the later photometry nor the spectra confirmed the proposed glint.** The early maximum of 10.61 parts per million (ppm) fell to 0.88 ppm in the later TESS sectors. The weighted spectral result was negative for each instrument. Neither test had much power at the brightness of the early maximum.

![Predicted duration and Doppler sweep, individual TESS measurements and eight responses to the predicted reflected spectrum](glint.png)

## One reflection, two observables

A flat surface with a constant orientation in the rotating orbital frame would show different parts of its star during the reflection. The angular width of the star sets the pulse duration. The incident and outgoing rays together predict the spectral shift. In this example the stellar absorption lines should sweep from about −106 to −77 km/s in 3.78 hours. The planet's own radial velocity changes much less over those hours.

The [geometry and timing test](https://github.com/Griboedow/seti-on-a-shoestring/blob/23f6bb1/glint/protocol.md) preceded the photometry. We [fixed phase 0.858333](https://github.com/Griboedow/seti-on-a-shoestring/blob/a123cd6/glint/forecast.md) and [the eight spectral predictions](velocity.csv) before acquiring the later TESS and ESPRESSO data. The HARPS spectra had already been used for [narrow emission lines](../doppler/men.md). The reflection test looks for a displaced copy of the stellar absorption spectrum.

## Light curve

The 24 files contain 461,476 two-minute records before cuts. We searched [176 eligible phases](early_scores.csv). In the [first twelve sectors](early_sectors.csv), 42 well-covered windows gave positive median amplitudes in ten sectors. In the [later twelve](late_sectors.csv), 36 windows contributed in ten sectors. Sector 94 had one suitable event and sector 95 had none. Only six of the ten measured sector medians were positive. The [later score](test.csv) had an upper rank of 0.1424 against a limit of 0.01. Aperture photometry gave a median of 7.94 ppm and rank 0.292. [Sky and position tests](detector.csv) used the same times.

For a perfectly reflecting plane sending light from the centre of the star, 10.61 ppm would require a projected area about **3.1% of the planet's disk**, equivalent to a circle of radius 2,460 km. This estimate multiplies the observed ratio by the disk-mean to central intensity ratio 1 − 0.30/3 − 0.22/6, then divides by the squared planet-to-star radius ratio. It is an illustration of the required scale. A surface at such an orientation need not exist.

We [inserted pulses](pulse_trials.csv) into both halves at every eligible phase. Signal amplitudes are in ppm relative to the median stellar light. A recovery required the selected centre to fall within half a pulse duration of the injected centre and pass the actual validation criteria. Of 176 overlapping phase placements, [14 passed at 10.61 ppm and 175 passed at 30 ppm](pulse_counts.csv). All passed at 100 ppm. These are sensitivity tests in one star's measured background. The zero-amplitude row repeats a single control, with no passage.

## The predicted stellar absorption lines

Of 213 HARPS nights, seven covered the selected glint. Of [37 selected ESPRESSO nights](espresso.csv), one had enough weight. The [combined spectral score](spectra.csv) was −0.855, with an upper rank of 0.8654. Only three of the eight responses were positive. Both wavelength halves had negative weighted results. Omitting the four residual components gave a rank of 0.7884.

There was **one direct overlap between a scored spectrum and usable two-minute TESS data**. At BJD 2458424.85691, the HARPS exposure spanned five minutes of sector 4. In that window the fitted TESS pulse was +31.0 ppm. The [HARPS response](HARPS2_scores.csv) was −0.33 in units of its own comparison scatter. The spectral scatter corresponded to about 227 ppm, too large to test such a small pulse in a single exposure. No usable TESS integration coincided with the one fully weighted ESPRESSO spectrum.

The dated ESPRESSO products turned out to be **sequences** of 235 constituent integrations in total. They supply barycentric vacuum wavelengths and UTC start times in the provenance filenames. We computed barycentric times at Paranal with Astropy, dividing the recorded integration time equally among the listed exposures. We used the sequence midpoint and summed exposure length for the promised 17 evaluation points. [Integrating across the individual exposures](timing.csv) changed the principal prediction from −102.804 to −102.798 km/s. Another ESPRESSO observation at the edge had weight 0.035 or 0.114 depending on timing. It cleared neither the 0.45 threshold for inclusion nor the zero-weight rule for controls. A pair of spectra recorded about 55 minutes apart at the two observatories had [correlation 0.997](registration.json) and relative shift −0.005 km/s on our common wavelength grid.

We added copies of the reference spectrum before the final continuum division, registration and nuisance removal. At the selected phase 10.61, 30 and 100 ppm all failed. The 300 and 1,000 ppm additions passed. Offsetting a 300 ppm injection by either sign of 5 km/s made it fail. The true spectrum of a stellar patch could be narrower or shifted by stellar rotation, and the orbit is approximate. The sensitivity of the spectral measurement is a major limitation.

## Reproduction

Run in this directory with the [existing HARPS cache](../doppler/findings.md). The input lists, the [file and code hashes](lock.json) and all predictions are kept with the results. The program that reads ESPRESSO files uses the air conversion from [the optical comb study](../teeth/spectrum.py).

~~~sh
python catalogue.py
python tess.py
python geometry.py
python tess.py early
python photometry.py
python tess.py late
python photometry.py --late
python injections.py
python espresso.py
python reflection.py
python timing.py
python figure.py
~~~

See also the [survey of 283 different planets](../facets/protocol.md).
