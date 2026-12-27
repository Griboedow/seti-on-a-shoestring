# Can an atmosphere hide one member of a line pair?

27 December 2026. **Design review only.** A source adding photons at selected wavelengths could make a planet appear less opaque in a strong absorption line than in a weaker one. Ordinary stellar and atmospheric physics can do this too. We checked papers, public projects and archive metadata. No validation spectra were opened.

## 1. Does the barium doublet reverse order on just one side of transit?

**Advance to simulation only.** [Kipping & Teachey](https://arxiv.org/abs/1603.08928) already proposed selective transit cloaking. Our [HD 189733 b plan](../blind/lines/plan.md) covers stellar line dilution. [Azevedo Silva et al., Appendix I](https://arxiv.org/abs/2210.06892) already plotted individual Ba II lines in WASP-121 b (CD−38 3220, 107.600° −39.097°). [Maguire et al.](https://arxiv.org/abs/2211.09621) used the two later transits below for atmospheric retrievals. Skip rediscovering barium or reporting a variable line by itself.

**Residual question.** In the planet frame, does 4934 Å absorb more than 4554 Å before mid-transit, with normal ordering afterwards, on two separate nights?

Both transitions start at the same ground level. For a common velocity profile, negligible stimulated emission and identical illumination, the [NIST transition rates and level weights](https://physics.nist.gov/PhysRefData/Handbook/Tables/bariumtable4.htm) imply

```text
r = τ4554 / τ4934 = 2 × (1.11 / 0.953) × (4554.033 / 4934.077)³ ≈ 1.83
D = covering fraction × (1 − exp(−τ))
D4934 ≤ D4554 ≤ r × D4934
```

Saturation drives the depths towards equality. This ideal screen gives a sanity check. Real isotope and hyperfine structure, different stellar line profiles and resonant re-emission can break the assumptions.

**Two VLT transits.** ESO ESPRESSO programme 106.21R1 covers both lines at resolving power 140,000. Individual exposures in the ESO manifests are grouped below by UTC date.

| Role | Observation | 200 s exposures |
| --- | --- | ---: |
| First test | 2021-01-27, 2982545 | [96](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2021-09-03T11:43:46.631) |
| Holdout | 2021-03-05, 2997587 | [7](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2021-09-03T14:52:35.687) + [86](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2021-09-03T14:52:35.718) |

With the period and orbital speed in Azevedo Silva et al., Table B.1, the planet moves about 2.5 km/s during one exposure, comparable to the instrumental 2.1 km/s. Simulate both effects. The main false positive is a stellar line distorted as the planet crosses the rotating photosphere, especially a blend near 4934 Å. The same geometry repeats each night.

1. Inject ordinary and selectively filled profiles into simulated exposures. Include stellar centre-to-limb variation, the moving stellar shadow, Fe blends, planetary winds, scattering and continuum fitting. Require ≥90% recovery of a reversal made by filling the early-transit 4554 Å line to the continuum at ≤1% joint false alarms before opening either night.
2. Freeze phase windows −0.035 to −0.020 and +0.020 to +0.035 relative to conjunction. Integrate excess absorption over ±15 km/s about the predicted planetary velocity. Require positive 4934 absorption in both windows and the specified reversal beyond a pre-calibrated joint null envelope.
3. Reject if nearby stellar lines or offset velocity tracks reproduce it, ordinary models explain it, or March fails the identical test. Both transits share an instrument.

**Independent check.** Reserve [La Silla HARPS, 16 December 2023 UTC](https://archive.eso.org/tap_obs/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+target%2Cinstrument%2Cdp_id%2Cmjd_obs%2Cexposure+FROM+dbo.raw+WHERE+ob_id%3D1000375526+AND+instrument%3D%27HARPS%27+ORDER+BY+mjd_obs), programme 112.25P3.001, observation 1000375526. The 54 exposures of 300 s span both windows. Recompute barycentric times and propagate the ephemeris independently. Match the predicted signal after roughly 3.8 km/s orbital smearing. Reject a persistent reversal if HARPS could have recovered it and fails. An underpowered check is inconclusive. Even agreement leaves natural emission in play.

## 2. Can isotope patches move against the weather?

**Hold for sensitivity.** On brown dwarf Luhman 16 B, a region exchanging ¹²CO for ¹³CO at fixed total CO could leave opposite moving residuals. Use only ¹²CO to predict a track, then test disjoint ¹³CO lines at that velocity. Repeat on night two with component A as a control. Clouds can change line formation depths and imitate the pattern.

[Chen et al.](https://arxiv.org/abs/2408.09606) already mapped weather and published [Doppler imaging code](https://github.com/alphalyncis/doppler-imaging-maxentropy). Their [IGRINS release](https://doi.org/10.5281/zenodo.13340163) has 56 spectra per night over two nights. [Independent modelling, §4.1](https://doi.org/10.3847/1538-4357/ae231d) reports difficulty detecting ¹³CO in the shared wavelength region. A patch contributing 5% of the light with a 1% local line contrast gives only 0.05% disk contrast against roughly 1.8% single-pixel noise even at S/N 55. Require synthetic recovery through telluric masks first. This is a calibration target.

## 3. Do water and methane disagree about deuterium?

**Skip ε Indi Ab.** Selective removal of deuterium from water faster than isotopic exchange might leave a water deficit relative to methane. [Catling et al.](https://doi.org/10.3847/1538-4357/ad99a9) discuss fusion on ocean worlds. A giant planet has different reservoirs and ordinary isotope fractionation. [Morley et al.](https://doi.org/10.3847/2041-8213/ab3c65) predict difficult HDO measurements. [Xuan et al.](https://arxiv.org/abs/2611.10129) already compared both carriers with [JWST/NIRSpec programme 8714](https://doi.org/10.17909/anqj-a832). Methane gives D/H of (5.4 ± 0.2) × 10⁻⁵ and water only a 3σ upper limit of 6 × 10⁻⁵. Those constraints allow equality.

**Scope.** Searches covered this repository, [Skydex finding titles](https://github.com/macrogrants/skydex/tree/7348e4bc2c620949f99f571c6ccecbaf8e8b8701/findings), arXiv and public archive records for the named targets, species and observing techniques. Some index queries were rate limited. The exact phase reversal and isotope track remain open in this review. A literature and code recheck is needed before testing either.
