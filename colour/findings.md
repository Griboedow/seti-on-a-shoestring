# Is LHS 1817 still as bright as a warm ring predicts?

**The broad infrared colour is bluer than predicted.** On detector 6 of SPHEREx the binary was just 0.35% above comparable M stars in Data Release 1. Keeping the [grey ring fitted to WISE](../ring/predictions.md) unchanged predicts 4.27%. The difference is modest compared with the 2.47% scatter among individual stars. The later Quick Release 3 images give +2.49%. A rise appears at the longest wavelengths in both releases. We are testing how common that spectral shape is.

![Measured LHS 1817 spectra, a grey-ring prediction and the effect of adding that ring to each comparison star](comparison.png)

## Primary comparison

We analysed 143 spectral images at the binary's **moving position** and 720 images of 20 other nearby stars. The [earlier study](../binary/findings.md) tested the sky position the system occupied in 2010. Here the [protocol](protocol.md) and [list of comparison stars](targets.csv) preceded opening the control images. We had already seen the binary. The same 20 stars establish the baseline for both releases. Images taken on the same scan share systematic errors.

| Measurement | DR1 | QR3 | Predicted with ring, DR1 | Central 68% of controls |
|---|---:|---:|---:|---:|
| 3.90–4.35 μm, D5 | +1.91% (35 images) | +3.40% (10) | +2.33% | −3.07% to +2.34% |
| 4.45–4.98 μm, D6 | +0.35% (43 images) | +2.49% (16) | +4.27% | −1.69% to +1.99% |
| Ratio of D6 to D5 after normalization | −1.52% | −0.87% | +1.90% | −0.58% to +1.40% |

We scaled fluxes to the same 2MASS Ks magnitude and estimated a smooth reference spectrum, giving the stars equal weight. We divided every measurement by the reference at its own wavelength, then took the median in each band. For every comparison star we excluded that star from its reference. [Measurements](photometry.csv) · [Target spectrum](target.csv) · [Per-star ratios](comparison.csv) · [Two-band comparison](ratios.csv)

The DR1 D6 measurement ranks tenth brightest of 21. When we added the median predicted ring flux to the measured spectra of the other stars, two of 20 still landed at or below the observed DR1 value. Only 11 of 20 became brighter than every unaltered control. The D6 to D5 colour is more discrepant. Both measurements of the binary were bluer than all 20 controls with a simulated ring added. The binary contains an active M star and a white dwarf. Its underlying spectrum, including absorption features, can differ from other M stars. D5 and D6 also sample different times. This weakens the case for a persistent emitter of this particular strength and temperature. It cannot rule out dust or establish that a component faded.

## Could image fitting cause the result?

- The primary D6 difference stays between +0.20% and +1.00% across stricter quality cuts, different smoothing widths and the closest 10 or 15 stars. Omitting any one control gives +0.24% to +0.45%. [Sensitivity table](sensitivity.csv)
- On 46 accepted DR1 D6 images in common, the compact fit gives a median flux 0.62% below the earlier simultaneous fit to several sources. Substituting that wider fit on the 40 common images in the wavelength interval gives +1.15%. The median centroid adjustment is 0.035 pixel for the target in this detector and release, versus 0.030 for controls. The mean fractions of excluded pixels in the fitting aperture are 1.9% and 2.0%, respectively.
- We screened for neighbours using the brightest unmasked sky-subtracted pixel 2.4–5 pixels from the star, divided by its core aperture sum. One control exceeds a median of 7.5% in either detector. Excluding it changes the primary result to +0.38%. Fainter neighbours, unresolved blends and spectra sampled at different detector positions remain possible. [Diagnostics](quality.csv) · [Alternate fits](quality_checks.csv)

## An unexpected change beyond 4.80 μm

After looking at the plot, we divided D6 at 4.80 μm. The median relative flux in the redder part exceeds the rest by **3.54% in DR1 and 4.02% in QR3**, versus 0.78% and 0.80% from the smooth ring. The contrasts in the three individual observing seasons are +1.91%, +5.41% and +4.02%. The largest among the first 20 comparison stars is +2.86%. The ordering persists with two other smoothing widths. [All contrasts](edge.csv)

We chose the wavelength boundary after inspecting both releases. The same instrument and reference stars enter both comparisons. Stellar molecular bands, a colour calibration error, wavelength sampling or a companion could mimic this pattern. The [next test](../edge/protocol.md) keeps the split and spectrum fixed and uses the remaining 85 comparison stars. Neither this feature nor the broad colour establishes a technological signal.

## Reproduction and credits

Use the [binary image cache](../binary/findings.md) and run `python collect.py`, `python photometry.py`, `python spectrum.py`, `python quality.py`, `python red_edge.py` and `python figure.py` in this directory. The [manifest](manifest.csv) records the control cutouts and SHA-256 hashes. The measured flux tables suffice for the spectrum, edge and plotting steps. Quality checks use the images again. DR1 and QR3 have different processing histories. [IRSA's release notes](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html) describe the releases.

This analysis uses SPHEREx data from NASA, the Jet Propulsion Laboratory and Caltech, retrieved through the NASA/IPAC Infrared Science Archive. Data releases are [DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://doi.org/10.26131/IRSA662).
