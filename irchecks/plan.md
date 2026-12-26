# Four forecasts from repeated infrared visits

Local plan before computing these scores. The project already analysed these observations, including the later years. This is a retrospective split, with no new sky data. A repeating pattern would warrant a check for ordinary variability and systematics.

## Prior searches and motivation

We searched arXiv and Crossref for NEOWISE debris variability, anticorrelated infrared changes, color hysteresis, achromatic dimming and orbital variability in polars. We compared the project results and methods.

* [Contardo & Hogg, Fig. 8](https://arxiv.org/abs/2403.18941) measured joint variability in these outliers. [Su et al., Fig. 4](https://arxiv.org/abs/2607.06684) studied changing dust emission. [Our earlier search](../switching/protocol.md) predicted two recurrent levels with **positive** changes in both bands. If a source shifts power between two spectra, it might instead repeat a **negative** relation. These bands alone cannot measure energy conservation.
* [Infrared color evolution](https://doi.org/10.3847/1538-4365/adc397) and [disk flux and color changes](https://arxiv.org/abs/2609.34868) have precedents. A delayed thermal response could trace an ellipse. Here we predict both components at a fixed clock, including handedness. Another possibility is increasing opaque coverage. We test continued fading at one fractional rate, extending the [single-source grey comparison](../losscolour/findings.md).
* [Harrison & Campbell](https://doi.org/10.1088/0067-0049/219/2/32) studied WISE light curves of polars. Our [magnetic comparison](../magnetic/protocol.md) measured early and typical later orbital amplitudes. [LHS 1817](../floor/findings.md) lost about 0.8 times its earlier semiamplitude in mean flux across missions. We ask whether another star repeatedly varies in that proportion **within** NEOWISE. Accretion alone might do this.

## Samples and time split

Use [early](../switching/early_visits.csv) and [late](../switching/late_visits.csv) calibrated NEOWISE visits at 3.4 and 4.6 µm (W1, W2), MJD <58474 and ≥58494. C targets are primary. D targets and local field stars are empirical checks. Omit the entire duplicate D05 field, retaining C50. For the binary test use only usable unsaturated W2 seasons in [band fits](../magnetic/band_fits.csv) from the same date ranges and [original sample](../magnetic/sample.csv), excluding LHS 1817.

Require at least eight visits in each half with three or more per approximate scan direction. Assign direction by the sign of cos(2πt) with t in Julian years from the first early visit. Subtract the mean within direction separately in each half from each variable including the model regressors. Scale fluxes by their respective early medians before centering. Use unweighted fits so that exceptionally precise seasons cannot dominate. Quality and coverage cuts are inherited, and temporal covariance can remain.

## Decision rules

Write x, y for centered fractional W1, W2 and R(v) for root mean square. For each half score a prediction p of v by 1 − R(v − p)²/R(v)². A zero denominator fails. Use the same early coefficients throughout, refitting only the direction means.

1. **Exchange.** Predict y = b x. Fit b by early least squares. Require b < 0 and R(x), R(y) ≥ 0.02 in both halves.
2. **Loop.** Fit early x = a cos(πt) + b sin(πt). Predict y = ±(a sin(πt) − b cos(πt)), choosing the better early sign. The two-year test period gives roughly four survey visits per turn. Require fitted semiamplitude ≥0.04. Use the lower of the two band scores.
3. **Fade.** Fit one early slope to the average of x and y versus centered time. Require slope ≤−0.01 per year. Both bands must follow that slope. Use the lower band score. This tests similar rates, allowing offsets between halves.
4. **Orbital component.** Predict the centered W2 mean from 0.8 times the centered orbital semiamplitude in mJy, both divided by the early median mean. Estimate the latter amplitude as sqrt(max(amp² − var_noise, 0)) using the fitted sine and cosine covariance. Require RMS ≥0.02 for both centered quantities in each half. Clipping and fitting both quantities to the same scans can bias this relation.

Require score ≥0.50 in each half. Only the highest early scorer meeting early cuts per primary test gets a formal prediction check, ties by identifier. Count other transfers descriptively. For each nominee compare the later score with 19,999 random reorderings **within direction**. Shuffle W2 against W1 for exchange, whole visits against time for loop and fade, orbital amplitude against mean for binaries. Use upper ranks including ties and the original, multiplying by four for the four forecasts, requiring adjusted rank ≤0.05. Exchangeability can fail with time correlations. This is a screen, not a significance claim for an artificial origin.

Inject signals into the measured series with seed 1817. For field stars use equal opposite sinusoids (period 2.7 years), a two-year quadrature pair with random sign, or a common linear fading. Try semiamplitudes 4% and 10% or slopes −1.5% and −3% per year. For binaries add a nonnegative sinusoidal amplitude varying from zero to twice those semiamplitudes at 2.7 years and 0.8 times this in the mean, in early median flux units after amplitude correction. Randomize phase once per source. Report recovery of both stages before competition and permutation ranking. These conditional injections omit extraction losses.
