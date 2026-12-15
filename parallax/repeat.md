# Same time or same field?

The first 64 forecasts are known. Two 30-minute frames passed the brightening cut. **No forecast was strong enough to test a deficit.** Structured sky in the background annulus inflates the noise for crowded fields.

[Image subtraction](https://doi.org/10.3847/1538-3881/aad68e) is established. We found no comparison of the [Gaia flare times](protocol.md) against displaced TESS windows at the same stars.

- Keep the original 64 as development data. Reserve the other 73 positive Gaia sequences as validation. Record the predictions before imaging. Draw a control one day earlier or later for every event using the source ID and event number, independent of TESS brightness.
- Subtract the median of the flanking images. Fit sky, scale and two position gradients outside the central three pixels. Measure a fixed aperture on the difference. Compare the central excess with both flanks, using propagated errors and temporal scatter. Require ≥5 noise scales against both to count a brightening.
- Compare paired brightening counts by exact sign test on discordant pairs, separately for validation. Retest the original missing-light and injection criteria. Directional emission would still require ruling out stellar spectra, image confusion and timing errors.
