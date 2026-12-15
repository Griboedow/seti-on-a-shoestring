# The fading depends on wavelength

| 2010 baseline | Loss at 4.6 µm | Predicted loss at 3.4 µm, grains / grey | Measured at 3.4 µm | Controls as far off, grains / grey |
|---|---:|---:|---:|---:|
| March | 5.60 | 2.66 / 4.67 | +0.51 | 12 / 38 and 0 / 38 |
| September | 6.21 | 2.95 / 5.18 | −1.40 | 0 / 17 and 0 / 17 |

All fluxes in mJy. The [grey prediction](protocol.md) overshoots both estimates. The comparisons share 21 later visits.

**Saturation limits the test.** All eight retained September frames have saturated pixels. Relaxing the cut can [reverse the sign](saturation.csv). Matching frames and calibrators across bands still gives losses of 5.65 and 6.21 mJy at 4.6 µm. A bias of just 2–3.4% at 3.4 µm could explain the grey discrepancy. [Simulated changes](comparison.csv) distinguish the spectra only 65–76% of the time.

[Method](methods.md) · Run `get.py`, `colour.py`, `saturation.py`.
