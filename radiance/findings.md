# LHS 1817 • Can a changing view of thermal material explain the infrared signal?

**Two fixed temperatures reproduce the March 2010 measurements at 4.6 and 12 µm exactly.** The changing component needs some material at **1,069 K or hotter** for the measured central values if each zone emits a grey spectrum and brightens at the same orbital phase. Exposed spherical grey grains at the [circumbinary stability scale](../ring/findings.md) reach only **710 K**. Wavelength-dependent emissivity can remove this temperature conflict. How the visible area would vary every 7.44 hours remains unexplained.

The weaker 22 µm data prevent an exact joint fit to the central values, even with arbitrarily many grey temperatures. This tension is sensitive to one additional scan and to the stellar colours. It supplies **no evidence for technology**.

![The changing infrared colour, a positive two-temperature model, the weak 22 micron trough and the effect of emissivity on distance](radiance.png)

## What the two stronger bands require

We used [12 simultaneous WISE scans](scans.csv), the [spectroscopic clock](../epoch/findings.md) and a positive sum of fixed spectra. Each zone has a stationary projected area plus a term proportional to 1 + cos θ. Phase zero places the white dwarf in front. The table gives [signed first-harmonic coefficients](fits.csv) in nominal mJy. The final columns give a [two-zone example](two_zones.csv) fitted to Ks and the W2 and W3 means and cosines. W4 was left out of that calculation. Its measurements were already known.

| Band | Mean | Cosine | Sine | Model mean | Model cosine |
|---|---:|---:|---:|---:|---:|
| W2, 4.6 µm | 132.35 ± 1.01 | 7.31 ± 1.43 | −1.18 ± 1.37 | 132.35 | 7.31 |
| W3, 12 µm | 33.10 ± 0.30 | 3.79 ± 0.42 | +0.28 ± 0.44 | 33.10 | 3.79 |
| W4, 22 µm | 11.14 ± 1.18 | 5.72 ± 1.60 | −0.66 ± 1.72 | 12.45 | 1.45 |

The 1,069 K component has mean projected area 7.92 × 10¹⁶ m² and disappears at minimum. A steady 380 K component adds 9.00 × 10¹⁷ m². Their mean isotropic-equivalent power totals 0.885% of the binary luminosity. Any positive grey mixture matching the two cosines requires at least [7.92 × 10¹⁶ m² and 0.748%](minima.csv) in the changing component alone. Actual power depends on emission geometry.

The cosine ratio W2/W3 is 1.93. A mixture averages individual ratios with positive W3 weights. At the 0.02067 AU stability scale even the hottest grey grains give only 0.95. At least [61% of the W2 cosine](hot.csv) must come from hotter material at the nominal ratio. Directly illuminated surfaces emitting from two faces or one face can reach 844 or 1,004 K. The latter is close enough given the errors. [Paired resampling](resampling.csv) gives a central 95% temperature range of 850–1,258 K. [Deleting one scan](delete_one.csv) gives 1,007–1,126 K.

## Why W4 matters

At phase 0.5 the fitted W4 flux is only **5.41 mJy**. The simultaneous W2 and W3 fits require at least **7.59 mJy** from grey spectra plus any positive combination of the 35 comparison-star colours and the adopted white dwarf, even without Ks. This [pointwise bound](trough.csv) permits different phases. A sinusoid fitted to sparse data can misrepresent the trough. In the [six actual scans](direct.csv) on the faint half of the orbit, the average shortfall is just **1.07 ± 1.16 mJy**. Five [field references](field_W4.csv) show W4 cosines between −0.19 and +0.90 mJy with errors exceeding 1 mJy.

The smallest simultaneous adjustment to all means, cosines and Ks is [1.009 marginal error units](distances.csv) for unrestricted grey temperatures, or **1.267** for 100–1,800 K. With each band's own usable scans, including W4 in scan 02777a where only W3 fails, those values [fall to 0.594 and 0.889](robustness.csv). The all-scan fit gives a W4 cosine of 4.90 ± 1.56 mJy before adjustment. Across [35 individual stellar templates](comparisons.csv), the restricted three-band distance spans 0.67–1.85. For W2 and W3 alone, 25 of 35 allow an exact solution and 33 are within one unit. These feasibility distances carry no statistical significance on their own.

## What could distinguish the models?

* **W4 at the same phase.** If all three central cosines are real, a grey mixture matching just those cosines also needs material [below 224 K](cold.csv), at least 0.134 AU out for exposed spherical grains. Its total varying area coefficient would have to exceed 6.24 × 10¹⁸ m². This large bound is [sensitive to W4 noise](bound_draws.csv). The full mean spectrum still fails.
* **Unsaturated W1.** At the central W2 and W3 cosines, every such grey mixture predicts at least **6.10 mJy** at 3.4 µm. The measured 1.55 ± 1.45 mJy comes from partially saturated data. The [wing test](../wings/findings.md) failed its positive control. The lower bound itself varies with the other bands.
* **Ordinary grains.** For emissivity falling as λ⁻² beyond 2 µm, [496 K variable and 215 K steady zones](grains.csv) fit all three means and both stronger cosines with Ks only 0.23 error units low. They predict 3.47 mJy in W1 and 0.61 mJy in W4. The hotter zone's average heating radius is 0.090 AU, with a local period of 9.57 days. An optically thin ring of fixed grains would not hide and reappear every binary orbit. The [stellar discs](occultation.csv) cannot eclipse a thin coplanar ring at the inferred inclination. A varying illumination pattern, different geometry, magnetic or stellar emission and calibration errors remain possible.

The [published protocol](https://github.com/Griboedow/seti-on-a-shoestring/commit/34772b1) concerns a known source and known photometry. [Methods, limits and reproduction](methods.md) distinguish the fixed tests from exploratory checks.
