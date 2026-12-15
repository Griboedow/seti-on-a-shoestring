# Follow-up on the selected source J1643−4505

This is a post-selection diagnostic. One of the 124 new sources passed the [locked detector](protocol.md) with a corrected p of 0.000407. The physically separate pre-pulse control was also extreme (z = −3.873 against −4.102 after the pulse). We examined the spectra of both contrasts and the full off-pulse profiles. A train near 2.19747 Hz is close to the [published spin frequency of J1644−4559](https://academic.oup.com/mnras/article/429/1/688/1025310), a much brighter nearby pulsar. The [flux and dispersion measurements](https://academic.oup.com/mnras/article/501/3/4490/6043219) make contamination plausible.

## Cross-window prediction fixed before fitting the residuals

Can the earlier quiet windows predict the contrast in later quiet windows? For both pairs the starts differ by 96 phase bins. The first pair begins at bin 246, the second at bin 641, so the displacement is 395/1024 of the measured rotation period. Use the same signed contrast, scale and offset in phase. Do not adjust this shift or refit the amplitude on the post-pulse windows.

Use the 832 complete rotations retained by the primary test. Split them in two contiguous halves. Fit each half of the pre-pulse contrast with a constant and the first 16 sine and cosine harmonics. Choose the frequency minimizing its squared error on a 201-point grid within ±0.0005 Hz of 1/0.455060 s. Predict the post-pulse samples of the *opposite* time half using that frequency and phase displacement. Join the two held-out predictions. Report correlation and residual variance relative to the original centered target, as well as the exact same 2/5 scores on the original, prediction and residual. Report the two halves separately and repeat with zero displacement as a timing control.

The first look at the spectra involved the same observation. This follow-up can diagnose a shared source of structure. It cannot provide a new detection probability or prove which physical source entered the telescope beam.
