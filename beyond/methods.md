# Predicting the carrier

Positions refer to when the light we now see left each star. Propagate B for (AB − AO + BO)/c, iterating the future length AB. O is the barycentre. Let k point from A to future B and n from A to O. In units of c the barycentric frequency is

f = 1420405751.77 Hz × (1 − vA·k) / [(1 − vA·n) γB (1 − vB·k)].

Use zero for missing radial velocity of A. Ignore gravity, orbital motion and acceleration. Allow ±3 times the larger of B's quoted velocity error and 0.75 km/s.

- Reserve the six scans of each [raw target](archive.csv). In the remaining catalogue require drift within 0.02 Hz/s of prediction, |drift| ≥0.01 Hz/s, and no comparison within 600 Hz.
- For raw spectra step through the allowed interval at 1 Hz. Follow the [observatory motion](../twoframes/sky.py) at every integration. Average interpolated, locally normalized excess power after clipping at eight scales. Standardize each track sum by its median and scaled MAD over frequency.
- Rank one frequency per pair by the weakest of the first two target scores and both target-minus-comparison scores. Require all four ≥3 and both comparisons <3. Test that exact frequency on the third pair. Require target and difference ≥3, comparison <3, and both empirical upper tails ×24 ≤0.05 against 4,095 shifted tracks. Check nearby frequencies and other directions for survivors. Measure recovery within 3 Hz using 32 injected tones per field at four strengths.

Use median and scaled MAD in 256-channel blocks per integration. Evaluate comparisons along the same hypothetical target track. Scale target, comparison and their difference separately using the same 4,095 controls, 36–155 kHz away. Inject into normalized target spectra with a squared-sinc response. Real filter response and sky sensitivity can differ.
