# A nearby stellar search and an orbital image of LHS 1817

**No star in the primary sample of 312 cleared both infrared cuts.** Of three outliers before the final quality cuts, two show severe blending. The third, LHS 1817, is a close M dwarf and white dwarf binary at 16.28 pc. Its 12 µm light shows modulation compatible with the orbital period. The sampling permits aliases. The variable component falls near the binary in images from 2010. This supports a stellar association for that component and supplies no specific evidence of technology.

![Colour residuals, a stationary-emitter prediction and an image-level injection test](stellar_test.png)

## What the search can detect

I selected stars by astrometry and optical and near-infrared properties before looking at WISE colours. The [Gaia Catalogue of Nearby Stars](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/649/A6) contains 2,575 entries with parallax ≥50 mas. Requiring motion ≥0.1″/yr, reliable astrometry, no GCNS pair within 30″, Galactic latitude |b| ≥15°, dwarf colours and luminosities, and precise Ks between 4 and 8.5 left 549 targets. See [the full selection](select_stars.py) and [counts by step](selection.json).

I propagated positions to 2010.5 and matched [AllWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) within 2.5″. Of 538 matches, 506 have unsaturated W3 and W4 detections at signal-to-noise ≥10 and ≥5. I required unflagged W3/W4 photometry, a single, point-like fit with reduced χ² below 2.5 in both bands, no other AllWISE entry within 10″, no [Gaia DR3](https://gea.esac.esa.int/archive/) non-single-star flag, adequate comparison stars and a DR3 radial-velocity error ≤5 km/s. Of 312 passing stars, 75 lacked both-band coverage in the original GCNS match. Unresolved binaries can survive these cuts.

For each target I predicted Ks−W3 and Ks−W4 from 48 other stars matched on BP−RP, Ks, absolute Galactic and ecliptic latitudes and displacement from the dwarf sequence. The 10,564-star comparison pool includes 20–100 pc stars with less detailed WISE quality information. A local colour slope and median set the baseline. Each residual must exceed three times the larger of the robust scatter and the photometric error with a 0.025 mag floor added in quadrature. I also required residuals ≥0.15 and ≥0.25 mag respectively. These are screening thresholds, without a calibrated false-alarm probability.

* The result stays at zero using 24 or 96 neighbours on the same 312 targets, or relaxing the velocity cut to include 318. The wider field has 13 unvetted hits among 10,240 supported comparisons.
* Adding equal colour excesses of 0.15, 0.20, 0.30 and 0.50 mag to both bands recovers 2.9%, 10.6%, 69.2% and 92.3% of the primary sample. This holds errors and selection fixed. Weak or cool emitters can readily escape detection.
* HD 53143 alone passes the W4 cut in the primary sample. Its +0.269 mag W4 residual is consistent with the presence of a [resolved debris disk](https://doi.org/10.3847/2041-8213/ac7729). The strongest joint near-miss, BD+21 2486A, has a Gaia companion 1.43″ away at the WISE epoch.
* Of the three dual outliers among 506 detections, HD 24916B and HD 4378A have W3 reduced χ² of 1,683 and 17.4 and brighter or comparably bright companions at 10.98″ and 4.81″. Both have extended-source flags. [The audit](audit.csv) includes ten other systems investigated using [SIMBAD](https://simbad.cfa.harvard.edu/simbad/), Gaia and [2MASS](https://irsa.ipac.caltech.edu/Missions/2mass.html).

## Test of the variable component

LHS 1817, Gaia DR3 1005873614080407296, fails the primary cuts because its Gaia radial velocity is missing and AllWISE lists a neighbour 9.52″ southeast. The GCNS velocity of +128.5 km/s should not be used as its systemic velocity. [Winters et al. (2020), Table 5](https://arxiv.org/pdf/2004.11225#page=15) give −0.71 ± 0.35 km/s, a period of 0.30992678 ± 0.00000048 days and reference BJD 2458357.72859 ± 0.00029.

![Map of W3 emission varying at the spectroscopic period](orbital_image.png)

I registered 13 usable March 2010 [WISE exposures](https://irsa.ipac.caltech.edu/ibe/docs/wise/allsky/4band_p1bm_frm/) using their sky coordinates. One additional frame has W3 reduced χ² of 72.78. I converted times to approximate geocentric BJD TDB, fitted a constant, cosine and sine at the published period to each resampled pixel, then rotated the two harmonic maps to the peak phase of the 5.5″ aperture. The fitted peak phase is 0.966, with about 0.015 cycles of propagated ephemeris uncertainty alone.

The variable core is **0.26″ from the mean W3 core**. Additional W2 registration changes this to 0.85″. A two-source Gaussian fit gives an aligned semi-amplitude of **10.8% of the binary's mean W3 flux** at the binary and −1.0% at the neighbour in the same units. Dropping each scan in turn gives 9.4–11.8% and −1.4 to −0.5%. Omitting the frame with a masked core pixel gives 10.8%. This spatial check uses the same exposures as orbital photometry. The resampled pixels are correlated. The fit cannot identify the origin of all steady emission or resolve sources within the core.

## Could a stationary emitter explain the colours?

LHS 1817 has residuals of +0.274 and +0.469 mag. Joint fits to [unWISE](https://unwise.me/) images with templates from 30 controls and the southeastern neighbour retain +0.276 and +0.491 to +0.504 mag. W4 deblending is uncertain. The [second 2010 visit](https://irsa.ipac.caltech.edu/ibe/docs/wise/cryo_3band/3band_p1bm_frm/) has much weaker W3 detections.

A separate set of 35 colour-matched nearby stars predicts W2, W3 and W4 magnitudes of 7.840, 7.711 and 7.541. AllWISE measures 7.777, 7.437 and 7.089. The inferred flux differences are about 6%, 29% and 52%. W2 carries a halo flag. With representative parameters from [O’Brien et al. (2026)](https://doi.org/10.1093/mnras/stag1195), direct light from a 6,300 K, 0.6 solar-mass white dwarf at log g = 8 contributes only about 0.4% of the M dwarf flux at 12 and 22 µm in a Planck approximation. Binary activity, dust, variability and unresolved contamination remain possible.

Assuming unchanged Ks and fitting a smooth component to the W3 and W4 residuals gives **582 K**. This merely interpolates two bands with two parameters. If steady and stationary, that component would contribute 3.38% of the later W2 flux at the old sky position. A 400 K component predicts 0.89% and misses W4 by only 1.46 error scales. See the [temperature grid](thermal_check.csv) using the [WISE passbands](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html).

By 2023 the binary had moved about 11″. Of 46 high-quality 2023–2024 [NEOWISE frames](https://irsa.ipac.caltech.edu/ibe/docs/wise/neowiser/p1bm_frm/), 24 allowed an empirical point-spread function from a nearby star. I fitted the moving star, registration derivatives, the neighbour, tilted sky and a fixed source. The old-position flux ratio had median −0.20% and frame scatter 0.52%. Eight rotated control medians span −0.34% to +0.10%. None of 81 trial positions within 5″ had a positive median. Injecting a shifted copy of the real stellar core at 3.4% recovered 3.18%. These diagnostic fits disfavor the steady 582 K background model. They give no formal exclusion for colder, structured or variable backgrounds.

**Decisive follow-up.** Repeat resolved 12–22 µm observations across the orbit. A component moving with the binary should lie near (91.377467°, +60.816334°) at 2030.0, 16.39″ from the 2010.5 site (91.374243°, +60.820606°). These linear predictions omit parallax and orbital motion.

## Reproduce

Run in this directory with the repository Python environment and network access. The scripts use the shared GCNS reader and image routines in [twins](../../twins/), the tracked [colour grid](../../infrared/model_colors.csv), and [IRSA TAP](https://irsa.ipac.caltech.edu/docs/program_interface/TAP.html). Raw images and catalogue caches are ignored. The compact measurements and both figures are included.

```sh
python select_stars.py
python screen.py
python audit.py
python images.py
python visits.py
python localize.py
python late.py
python lhs.py
python figure.py
python verify.py
```
