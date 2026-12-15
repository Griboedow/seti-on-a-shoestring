# Can neighbouring observers receive different signals?

A beam focused on one telescope would need an exceptionally large aperture to put its first dark ring at the other. The scale is about **2 AU for PSR J0953+0755** and **130 pc for FRB 20220912A**. These are diffraction calculations for a filled circular aperture, with no lens and ideal phase control. Plasma along the path can change what each site receives even under broad illumination.

| Simultaneous observation | Projected baseline | Departure angle between sightlines | First null diameter across the sensitivity grid |
|---|---:|---:|---:|
| Parkes and FAST, 1,369 MHz | 6,993 km at scan midpoint | 8.65 × 10⁻¹³ rad | 1.84–2.34 AU |
| Nançay and Westerbork, 1,271 MHz | 692 km near B2 | 6.67 × 10⁻²⁰ rad | 117–140 pc |

The angles follow from distance and geometry. Neither measurement resolves a beam. A transmitter one Earth diameter across aimed at the first site would lose less than 8 × 10⁻⁹ of peak power at the other in either example, across the stated grid.

## What the two records show

* **Pulsar.** [The two readers](../paired_pulses/README.md) agreed on 2,574 of 2,600 median decisions and 309 of 324 brightest positions. A positive gain constant within each eight-pulse block preserves the brightest position. The sites can share pulse order despite different gains. Only the Parkes side has [independent raw confirmation of the sequence](../parkes_count/README.md).
* **Burst.** A circular Gaussian image on three illustrative Galactic screens predicts narrowband scintillation correlations of 0.9942–0.9994. The [measured intensity profiles](../two_sites/README.md) agreed strongly at the fitted peak, yet only 125 of 233 eligible curvature signs agreed elsewhere. The best single scale factor left 87.7% of the Westerbork curvature vector's norm unexplained. Ten copies of the Nançay shape in real Westerbork background left 68.1–84.4%. This is one burst with unequal sensitivities. The comparison cannot separate spectral weighting, instrument response, alignment and propagation.

A high correlation of **scintillation gains** does not imply matching **noisy signs**. Both experiments lack a calibrated pair of electric fields. Neither establishes spatial coding, deterministic chaos or a sender.

[Protocol](protocol.md) · [Geometry, propagation and controls](methods.md) · [Numerical audit](audit.json)

Run `python -B verify.py` here with NumPy, SciPy and pyerfa. The verifier uses the small tracked reductions in the neighbouring studies. `python -B geometry.py` prints the complete numerical audit offline.
