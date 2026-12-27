# LHS 1817 in the Spitzer archive

**Spitzer measured 8.22 ± 0.64 mJy at 24 µm on 21 October 2008.** This is about 30% above the flux of similar M dwarfs after matching their Ks brightness. It falls below the prediction for a steady grey dust ring and agrees with a separate stellar continuum model within its uncertainty. The excess relative to matched stars predates WISE. A single Spitzer visit cannot establish periodicity, the physical mechanism or a technological origin.

![Spitzer image, comparable stars and the two predictions](spitzer.png)

## What was independent

The [Spitzer archive search](https://irsa.ipac.caltech.edu/ibe/sia.html) found AOR **26051584**, target LSPM-46__1RXS_J060530.4+604922, from [Michael Liu’s programme 50356](https://irsa.ipac.caltech.edu/data/SPITZER/docs/files/spitzer/Spitzer_galactic_cryo.pdf#page=193). This was a targeted debris-disc programme. Its selection for apparent youth does not establish this close binary’s age.

Before commit `16f942a`, the analyst measuring Spitzer had located the observation, inspected the images and seen rough pixel sums. The observation identifier and timing were shared. No flux or brightness estimate went to the analyst producing [the fixed predictions](../ring/predictions.md). The measuring analyst completed the calibrated aperture result, field checks and empirical comparison before reading those predictions. The colour conversion below followed that exchange. This was an internal separation of the two analyses, with one shared project and public archival data. The measurement procedure had no advance registration.

The [frame list](frames.csv) contains 16 distinct 24 µm exposures in 77 seconds, including two short 1.57 s frames. The 14 regular 2.62 s exposures span [orbital phases](../phase/spitzer.csv) **0.18710–0.18972**, with a common ephemeris uncertainty of ±0.018 cycle. The 28 exposures at 70 µm span 0.19157–0.20377. See [the spacecraft time correction](../phase/spitzer.py) and [the spectroscopic orbit](https://doi.org/10.3847/1538-3881/ab8d31). The same sky images underlie the different Spitzer reductions.

## Position, confusion and calibration

The Gaia DR3 1005873614080407296 position propagated to the visit, including parallax from Spitzer, is (91.373999°, +60.820976°). The 24 µm core lies 0.13″ west and 0.59″ south. A Gaia star 27″ west shows almost the same offset. Their differential residual is **0.093″**. That is a consistency check from one reference star, with no claim of that absolute precision.

The [previously identified neighbour](../shortwave/hosts/allwise.csv) lay 10.54″ southeast at this epoch if stationary. I fitted both positions together with a tilted sky using the compact source 41.5″ away as an empirical point-spread function. The neighbour’s signed flux was −0.74% of the central source, with [rotated positions](neighbor.csv) ranging from −4.24% to +4.69%. Injecting a shifted 25% copy of the real target core recovered 25.64%. This weakens a blend with that particular neighbour. The 5.66″ core can hide a closer contaminant.

The calibrated mosaic is already in MJy/sr. I integrated fractional pixels using the local sky area, a 13″ aperture, median sky at 20–32″, an 8″ mask over the western star and the [handbook correction](https://irsa.ipac.caltech.edu/data/SPITZER/docs/mips/mipsinstrumenthandbook/50/) of 1.17. The uncertainty combines a 0.36 mJy robust scatter across 71 [field apertures](blank_apertures.csv), [4% absolute calibration](https://irsa.ipac.caltech.edu/data/SPITZER/docs/mips/mipsinstrumenthandbook/MIPS_Instrument_Handbook.pdf#page=91) and a 5% aperture allowance in quadrature. Background annuli overlap and systematic terms are approximate.

* [Apertures](apertures.csv) of 7″, 13″ and 20″ give 8.01, 8.22 and 8.52 mJy. Removing the sky mask gives 8.11 mJy at 13″. The two enhanced mosaics give 7.95 and 8.03 mJy.
* The 14 regular native frames have a median of 8.11 mJy, with 8.22 and 8.00 mJy in the two dither groups. A 19.48 mJy outlier has isolated bright pixels 5.2″ and 10.7″ from the target. It remains in the table and median.
* The filtered 70 µm map gives **6.0 ± 9.3 mJy**, using a 16″ aperture, 18–39″ sky and a factor of 2.04. The unfiltered map gives 4.0 ± 9.8 mJy. A three-scatter sensitivity near 28 mJy cannot distinguish the 0.84 and 1.41 mJy predictions.

## Two ways of estimating starlight

In the [Spitzer Enhanced Imaging Products](https://irsa.ipac.caltech.edu/docs/knowledgebase/spitzer_seip.html) catalogue, SSTSL2 J060529.73+604914.9 has profile and aperture measurements of 8.629 and 7.918 mJy. Their respective quoted statistical errors of 0.070 and 0.058 mJy omit important method differences.

I selected 1,149 nearby dwarfs using optical and near-infrared data, searched around positions propagated to 2008 and retained 34 other stars after [quality cuts](reference.py). Among the 14 within 0.1 mag of the target’s Gaia BP−RP, the medians after scaling to Ks = 8.176 are 6.509 and 6.121 mJy. LHS 1817 lies **32.6% and 29.4% above** those medians, respectively. Using 24 stars within 0.2 mag gives 32.3% and 29.4%. This [empirical comparison](control_stars.csv) is sensitive to non-contemporaneous Ks, stellar activity, unresolved companions and the selection of catalogued detections.

The separate prospective model used published luminosity and temperature, a white dwarf and an 8% allowance on the M dwarf continuum. Its stellar prediction is higher than the empirical baseline. Using [MIPS colour factors](https://irsa.ipac.caltech.edu/data/SPITZER/docs/mips/mipsinstrumenthandbook/51/) interpolated at 3,220 and 582 K changes the predictions only slightly. The measured value remains in nominal pipeline units.

| Fixed model | Monochromatic 23.68 µm | Nominal MIPS | Measured minus model | Combined scales |
|---|---:|---:|---:|---:|
| Stars alone | 7.19 mJy | 7.17 mJy | +1.05 mJy | +1.07 |
| Stars and steady edge ring | 10.76 mJy | 10.69 mJy | −2.46 mJy | −2.10 |

[Combined scales](comparison.csv) use half the model’s 16th–84th percentile span and the measurement error in quadrature. These ratios are descriptive. A single 582 K correction approximates the ring’s temperature range. For an additional [cross-band check](w4_translation.csv), integrating the existing W4 response against CALSPEC Vega and the two spectra translates the empirical W4 baseline and excess to 6.65 + 3.54 = 10.20 mJy at MIPS. A [3.3% response shift](https://arxiv.org/abs/1411.5444) gives 10.10 mJy. This check uses the later W4 measurement. It cannot remove phase differences, variability between epochs or continuum uncertainty. The data weaken the particular constant ring prediction without excluding dust or binary-related emission.

## Coverage and prior work

[Pointing-centre searches](coverage.csv) in ESASky found no nearby MIRI, ISO, Herschel or pointed AKARI/IRC observations. Large footprints can extend from outside those cones. No matches appeared in the AKARI IRC/FIS, IRAS PSC/FSC or MSX cones. Typical [IRAS FSC](https://irsa.ipac.caltech.edu/IRASdocs/surveys/fsc.html) thresholds near 200 mJy and [AKARI’s](https://doi.org/10.1051/0004-6361/200913811) roughly 90 mJy single-scan limit at 18 µm are much too shallow. These empty searches give no local upper limits.

I checked [50 SIMBAD references](references.csv) and searched under LHS 1817, G 249-36, LP 86-173, J06054+608, 2MASS J06052936+6049231 and the X-ray and Spitzer names. Previous work discusses [optical modulation](https://arxiv.org/abs/2004.11225), [high activity](https://doi.org/10.1051/0004-6361/202451585) and [direct UV detection of the white dwarf](https://doi.org/10.1093/mnras/stag1195). A [later check of the original WISE releases](../review/precedents.md#lhs-1817) found variability flags in March W3 and September W2. The catalogs do not measure the orbital waveform. This search cannot establish priority.

## Reproduce and credit

Run in this directory with the repository Python environment and network access. The scripts use the shared [GCNS reader](../twins/fetch.py), existing [neighbour positions](../shortwave/hosts/allwise.csv), [calibrations](../ring/inputs.py) and [prediction table](../ring/predictions.csv). The [archive manifest](products.csv) points to the original data. Raw files stay in the ignored data directory.

```sh
python retrieve.py
python coverage.py
python reference.py
python photometry.py
python compare.py
python figure.py
python verify.py
```

Based on observations with [Spitzer/MIPS](https://doi.org/10.1086/422717), operated for NASA by the Jet Propulsion Laboratory, California Institute of Technology. The NASA/IPAC Infrared Science Archive at Caltech provided the public Spitzer products under [IRSA’s data terms](https://irsa.ipac.caltech.edu/data_use_terms.html). Additional data and services come from ESA/Gaia/DPAC, 2MASS, ESASky, and CDS SIMBAD and VizieR. Upstream data retain their respective terms.
