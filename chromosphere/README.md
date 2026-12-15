# LHS 1817 — which star emits the hydrogen line?

**The dominant Hα emission moves with the M dwarf.** Between two 2013 observations and a 2015 observation, the line shifted redward by 199 and 185 km/s. The rest of the optical spectrum shifted by 196 and 194 km/s. Emission tracking the white dwarf would have moved in the opposite direction. A constant gravitational redshift cannot change the direction of either shift.

**No later spectrum establishes what produced the [2010 infrared signal](../phase/findings.md).** We found one striking calcium excursion in 2018. It accounts for nearly all the apparent enhancement at the old infrared phase. Neither the recurring signal nor the two predictions for that one visit passed the prespecified tests.

![Measured hydrogen velocities and orbital tracks, calcium contrast by phase, the three calcium peaks on 11 February 2018, and a comparison with near-simultaneous broadband photometry](lines.png)

## The optical velocity reversal

The [orbital solution](https://arxiv.org/pdf/2004.11225#page=15) was published independently of this test. The opposite track assumes a 0.27 solar-mass M dwarf and a 0.80 solar-mass white dwarf, within the range discussed by [O’Brien et al.](https://doi.org/10.1093/mnras/stag1195). Positive velocity means recession. The optical comparison is descriptive.

| UTC date | Instrument | Phase | Hα measured | M dwarf predicted | Opposite track |
|---|---|---:|---:|---:|---:|
| 2013-02-18 | LAMOST | 0.196 | −131 | −119 | +39 |
| 2013-12-27 | LAMOST | 0.253 | −116 | −126 | +42 |
| 2015-02-19 | FAST | 0.894 | +68 | +77 | −27 |

Velocities are in km/s. The line shifts match the motion of the visible star to within 12–13 km/s per spectrum. All three profiles show emission. Their approximate pseudo-equivalent widths range from −7.4 to −7.8 Å, using the convention that emission is negative. These spectra cover only two distinct velocity regimes. The two blue observations come from one instrument and the red one from another. A [comparison excluding Hα](optical_alignment.csv) checks the relative velocity calibration across instruments. The observations cannot distinguish the stellar surface from nearby gas moving with the M dwarf or exclude a weaker line from the white dwarf. They do not measure an orbital change in line strength.

[Line fits and timing](halpha.csv) · [Identification and calibration checks](methods.md#optical-spectra)

## Does calcium brighten repeatedly near the infrared maximum?

For [Gaia DR4](https://arxiv.org/abs/2612.06191), the [plan](protocol.md) was [published before the spectral fluxes were examined](https://github.com/Griboedow/seti-on-a-shoestring/commit/66a7e10). We measured the [three Ca II line cores](https://doi.org/10.1051/0004-6361/202660195) in 58 of 63 released spectra from November 2014 through August 2019, spanning 23 observing groups. The fits compare the line peaks with the local stellar spectrum. A cosine coefficient measures half the difference between phases 0.95 and 0.45 in the fitted first harmonic. Its uncertainty here is a group jackknife standard error.

| Tested contribution | Peak height, % of local reference | Adjusted one-sided tail area |
|---|---:|---:|
| M dwarf, cosine at the infrared phase | +1.13 ± 1.14 | 0.899 |
| Opposite track, cosine | −0.32 ± 0.65 | 1.000 |
| Opposite track, steady component | −0.31 ± 0.62 | 1.000 |
| Opposite track plus 50 km/s, cosine | −0.58 ± 1.01 | 1.000 |
| Opposite track plus 50 km/s, steady component | +0.76 ± 0.69 | 0.576 |

All five tests failed the 0.05 family threshold. Placing the same M-star test 400 km/s to either side gave −0.81% and −1.51%. Three separate [5% synthetic cosines](injections.csv) returned 4.96–4.97% and passed in these data. This demonstrates sensitivity to the specified narrow profiles. It supplies no direct limit on infrared flux or magnetic field strength. A constant line on the M dwarf is absorbed into the reference spectrum.

[All estimates](calcium.csv) · [Per-visit measurements](epochs.csv) · [Sensitivity checks](checks.csv) · [Mean profiles](profiles.csv)

## One visit dominates the result

On 11 February 2018, at phase 0.90055, the M-frame contrast reached **+21.5%**. The previous Gaia spectrum, 1.78 hours earlier, gave +1.3%. In a separate descriptive fit the [three excess peaks](event_lines.csv) were at +78, +82 and +82 km/s. The M dwarf was expected at +73 km/s and the opposite component at −25 km/s. The feature is narrower than the fixed template, explaining the larger individual peak heights in panel C.

The M-star cosine falls from +1.13% to **+0.07%** if that one measurement is removed. One of the two contributing RVS detectors has a saturation flag somewhere in its spectrum. Both detectors contributed around all three calcium lines. The public spectra cannot establish whether each detector independently recorded the peaks. Removing all five retained transits with a saturation flag gives −0.41%. These exclusions are diagnostics performed after the original test. We did not search for a different phase to restore the signal.

### Two checks of the selected visit

* **Broadband light.** We [fixed a prediction](https://github.com/Griboedow/seti-on-a-shoestring/commit/0d284eb) using the calcium event before examining Gaia epoch photometry. G rose 0.47% above its predicted level and BP/RP rose 0.98%. Both were within one robust scale of ordinary variation. The joint score ranked **13th of 96** or 9th of 51 with matched RVS data. All [nine individual G measurements](event_af.csv) were above the phase prediction. The [nearby comparison star](neighbor.csv) changed by +0.01% in G. The signal fell short of the required amplitude and rank. The G, BP and RP photometric timestamps preceded RVS by 56, 26 and 19 seconds.
* **Hα in the low-resolution red spectrum.** We [fixed a second prediction](https://github.com/Griboedow/seti-on-a-shoestring/commit/e4d7932) before opening the spectral arrays. At 21 seconds before RVS, the estimated extra emission was **−0.85 nm** relative to the ordinary phase curve, ranking 74th of 95 or 37th of 51 with RVS. Here positive values would indicate more emission. The empirical scatter of 1.17 nm exceeds the entire approximately 0.75 nm ground-based line. The estimate is sensitive to wavelength registration. Its negative sign does not establish absorption. This spectrum and the integrated RP measurement share observations.

These later observations support ordinary activity on or near the M dwarf. They cannot establish a white-light flare at the selected visit, magnetism of the white dwarf, or the origin of the much stronger [2010 mid-infrared variability](../magnetic/findings.md). There is no evidence here of a technological source.

[Photometric prediction](flare_protocol.md) · [Photometric comparison](photometry.csv) · [Hα prediction](xp_protocol.md) · [RP line tests](xp_lines.csv) · [Methods, full data credits and reproduction](methods.md)

## Acknowledgements

[Guoshoujing Telescope](https://www.lamost.org/dr12/v2.0/) (the Large Sky Area Multi-Object Fiber Spectroscopic Telescope LAMOST) is a National Major Scientific Project built by the Chinese Academy of Sciences. [Funding for the project](https://www.lamost.org/dr11/) has been provided by the National Development and Reform Commission. [LAMOST](https://lamost.org/dr12/) is operated and managed by the National Astronomical Observatories, Chinese Academy of Sciences.

We used the [CfA Optical/Infrared Science Archive](https://oirsa.cfa.harvard.edu/), [CDS VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/159/290) and data from ESA’s [Gaia mission](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions, especially participants in the Gaia Multilateral Agreement, fund DPAC. ESA/Gaia/DPAC/CU5 supplied the [DR4 PhotPipe calibration library](https://www.cosmos.esa.int/web/gaia/gaiaxpy). We thank the members of DPAC, in particular CU5 and the Cambridge Institute of Astronomy Data Processing Centre, for developing and maintaining [GaiaXPy 3.0.0](https://doi.org/10.5281/zenodo.24749625).
