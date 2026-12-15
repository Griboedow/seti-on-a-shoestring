# Could a steady beam look like a flare?

A distant emitter tracks our system's barycentre. A steady beam illuminates a small patch of the plane perpendicular to the star. TESS moves through that patch. **Predict the next brightening from where the telescope goes.** The date can differ from an annual repeat.

[Targeting calculations](https://doi.org/10.3847/1538-4357/aae380) address beam width. [Seli et al.](https://arxiv.org/abs/2412.12989) measured flare shapes. We found no published test matching stellar flashes by the telescope's projected barycentric position across years.

1. Use [well-extracted stellar events](https://zenodo.org/records/14179313) in sectors 1–69. Keep 6–180 minute half-maximum widths. Assume a central crossing of a circular Gaussian beam. Multiply width by transverse speed to estimate its diameter D.
2. Use [JPL positions](https://ssd.jpl.nasa.gov/horizons/) and [target lists](https://tess.mit.edu/public/target_lists/target_lists.html) in sectors 70–106. Predict closest approaches within D/2 after ≥300 days. Require a shift from a sidereal-year repeat of ≥3 predicted widths. At miss distance b expect peak A × 2^(−4b²/D²) and width D divided by local transverse speed.
3. Keep the smallest b/D per star, breaking ties by predicted amplitude. Take up to 512 closest stars. Freeze predictions and measurement rules before reading later fluxes. Test both raw and corrected light, shifted times and injected profiles.

A flare-selected sample can miss symmetric pulses. Off-centre crossings, changing aim and intermittent beams can evade this test.
