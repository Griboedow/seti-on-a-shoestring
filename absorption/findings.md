# Molecular absorption in LHS 1817

**LHS 1817 has unusually strong absorption near 2.3 μm for its spectral type. Other M dwarfs with strong sodium lines show much the same pattern.** This makes the choice of comparison stars important. At 4.8 μm the change is larger than our simple stellar models predict. A smooth source of heat also has trouble explaining the colours. Neither result identifies a technology.

![SPHEREx measurements relative to twenty M stars and the different predictions in the two bands](atmosphere.png)

## Can an ordinary star produce the rise?

We reproduced the [original comparison](../colour/findings.md). Divide each flux by the reference for 20 similar stars, then compare the median above 4.80 μm with the median below it, within 4.45–4.98 μm. The split was chosen after seeing the data. Both releases use the same reference.

| D6 contrast | DR1 | QR3 |
|---|---:|---:|
| LHS 1817 | +3.54% | +4.02% |
| Largest among 3000–3500 K, log g = 5 models against the observed reference | +1.22% | +1.14% |
| Largest when both stellar spectra vary within either model family | +1.30% | +1.89% |
| Largest for two-temperature mixtures preserving 3220 K | +0.96% | +0.88% |
| WISE grey ring added to the observed reference | +0.78% | +0.80% |

These separate maxima apply only to the tested grid. Several much colder 2600–2800 K models reach 3–4.5%, but they predict a strongly negative K index, unlike the measured positive one. The published effective temperature is [3220 K, with an uncertainty near 70 K](https://arxiv.org/abs/2607.11320). Of 12 observed SpeX library stars, ten had enough matched wavelengths for DR1 and eight for QR3. All gave smaller contrasts than LHS 1817 on their own wavelength subsets. Gl 213 slightly exceeds the DR1 value with looser cuts. These stars are earlier than the target and the ground-based M band is difficult to calibrate. [All predictions](predictions.csv) · [Sensitivity](stress.csv) · [SpeX library](irtf.csv)

A single 180–1200 K blackbody scaled to reproduce this rise against the empirical photosphere would make D6 redder relative to D5 by about 3–16%. LHS 1817 is instead 0.9–1.5% bluer. This challenges a simple steady continuum. Different observing times, a different underlying star and multiple components could change that conclusion.

## A prediction in a second band

We [fixed the models](locked.csv) before measuring a second CO band. The [planned SPHEREx D3 test](protocol.md) yielded **zero usable images**. Only 5.7–40.5% of the expected point-source profile survived the masks in the 13 selected exposures, below the initial 80% threshold. Both image fits failed the quality cuts. [Mask record](d3_photometry.csv)

We then [specified a replacement test](extension.md) before opening the [2013 IRTF SpeX spectrum](https://irsa.ipac.caltech.edu/data/IRTF_Extra/MEarth/spectra/J0605+6049_tc.fits) of LHS 1817. We sampled it at the two sets of D3 wavelengths. **These are two calculations on one spectrum.** Our K index compares 2.31–2.405 with 2.18–2.26 μm after removing a Rayleigh–Jeans slope.

| K index | DR1 sampling | QR3 sampling |
|---|---:|---:|
| LHS 1817, SpeX | +0.69% | +0.58% |
| Median of 40 M5V stars in the same archive | +2.96% | +2.88% |
| Nominal 3200 K models, ACES and BT respectively | +2.77%, +2.07% | +2.28%, +1.68% |
| Closest models to the D6 contrasts, ACES and BT | +3.15%, +1.63% | +3.15%, +1.00% |

Only two of 40 comparison stars had a lower index. The local depth of the 2.30 μm band head was 4.30%, above 39 of 40 and a median of 3.21%. Both measures depend on other molecules and continuum calibration. The four [models resampled through the SpeX coverage](mearth_models.csv) still predict higher K indices. The smallest differences are comparable to the scatter among stars. We lack a precise calibration error for the spectral slope. [Measurements](mearth.csv) · [Checks](mearth_test.csv)

## Why the comparison group matters

![Sodium strength and the coefficient of the molecular absorption template, with a spectral alignment check](chemistry.png)

The [original controls with archived spectroscopy](matches.csv) differ from LHS 1817. In [Terrien et al.](https://arxiv.org/abs/1509.01565), nine have near-infrared types M3.67–M4.38 versus M5.12 for the target. In [Newton et al.](https://arxiv.org/abs/1310.1087), five have sodium equivalent widths of 5.28–6.71 Å versus 8.69 Å. The close colour match alone misses these differences. The temperature indices overlap, so a subtype difference alone cannot establish the temperature difference.

In the 40 M5V comparison stars, sodium strength tracked the additional CO-like structure in the K spectra (Spearman ρ = 0.91). A line fitted to those stars predicted an absorption coefficient of 0.276 for LHS 1817. We measured 0.258. The difference is smaller than the leave-one-out error of 0.061. This relation was discovered after inspecting the spectra. [Line measurements](structure_stars.csv) · [Sodium tests](sodium.csv)

We [froze the relation](repeat.md) and tested it on [40 more M5V stars](repeat_stars.csv). All passed the checks. The correlation weakened to 0.63, but the fixed prediction reduced the root mean square error by **36%** against a constant (0.063 versus 0.099). Errors for the band head and broad K index fell by 21% and 29%. No new star reached the sodium strength of LHS 1817. Only one in the original comparison did. The repeat therefore tests the general association more strongly than its behaviour at the target's extreme. [Repeat results](repeat_test.csv)

Assigning the same fractional change to the model's strong CO lines at 4.8 μm gives only about +0.15 to +0.48% in D6. This is a scale experiment. The two bands form at different depths and can saturate differently. It cannot exclude a stellar origin. The decisive comparison would measure **both molecular bands at the same epoch** for LHS 1817 and active M5 stars matched in sodium strength, with an independent instrument. [Methods, credits and reproduction](methods.md)
