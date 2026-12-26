# Three predictions on orbital clocks

Local plan before computing scores. These measurements were studied for other questions. A split tests transfer to later observations within the archive. It cannot provide fresh independent confirmation.

We searched Crossref for Kepler transit timing variations, odd/even vetting, artificial transits, refraction and forward scattering. We also checked the cited surveys and the repository's [results](../RESULTS.md). We set aside a generic odd/even depth test already used in [Kepler DR25](https://doi.org/10.3847/1538-4365/aab4f9). The tests below ask for more structure.

## Fixed decisions

Make one forecast per question from the early sample. Score a vector of block estimates by its signed sum divided by its Euclidean length (zero at zero length). Select the largest **weaker** early score of two components. Break ties by ascending phase or numeric identifiers. Freeze choices before calculating later scores. For each later component flip signs independently across blocks, counting ties against the forecast. Enumerate up to 16 blocks, otherwise use 19,999 random masks plus the observation. Demand **both** one-sided upper ranks ≤0.005. This assigns 0.005 per forecast within the ten searches, conditional on sign symmetry, independent blocks and no leakage across time. No independence between the two components is needed. Report misses for missing coverage. Also show a dependence check combining successive pairs of late blocks.

### 4 · Two reflected peaks

[Jaiswal](https://arxiv.org/abs/2306.07859) considered reflections and [glint](../glint/protocol.md) looked for one pulse. Two symmetrically placed reflectors could instead give simultaneous orbital **patterns** with comparable folded heights at opposite offsets from transit. Use the existing π Men c TESS sector medians over repeated orbits. This is a test of average structure, with no claim that both pulses occur on the same orbit.

Pair each grid phase between 0 and 0.5 with one minus that phase. Use sectors measuring both. Require at least eight in each half. Use corrected ppm as block estimates. Require positive medians with ratio between 0.5 and 2 in each half, plus positive aperture medians in validation. Select among eligible early pairs. Check whether adding equal 10 or 30 ppm to both central phase estimates in every sector recovers the prediction. This tests processed amplitudes only and omits the response at adjoining phases. Smooth phase variations, reflected starlight, transit leakage and the [mask artifact](../clockwork/findings.md) can also produce two peaks.

### Kepler sample

Use [Holczer et al.](https://doi.org/10.3847/0067-0049/225/1/9) tables 2–3 with [NASA KOI dispositions](../transits/manifest.json), confirmed planets only. Require Out and Over both zero, positive reported uncertainty for the quantity used, and for depths a free fit (absolute fractional variation below one, error below one). Split at expected BJD 2455690. Group by integer transit number divided by block length, taking the floor. Drop blocks spanning the split. Require nine usable blocks per half, including for injections. Use late coverage only for this cut. Equal block weights limit the influence of a formally precise fit.

### 5 · Parity on two planets

[Wright et al.](https://arxiv.org/abs/1510.04606) discussed depth sequences. The [previous comparison](../transits/findings.md) used longer patterns across unrelated stars. Here require that **two planets of the same star** each repeat a fixed alternating depth pattern at their own period, as alternating projected areas might. In blocks of four slots with at least three measured depths fit a constant, linear trend and (−1)^n. Use the fitted parity coefficient with its sign fixed from the early sum for each planet. Rank pairs on the same KIC. Stellar spots, a mistaken binary period and sampling can mimic parity.

### 6 · A balanced timing pattern

[Gravitational chopping](https://doi.org/10.1088/0004-637X/802/2/116) can give harmonics. The [previous search](../timing/design.md) tested isolated plateaus. A schedule of apparent delays and advances could instead repeat the balanced eight-slot sequence +−−+−++−. It has zero sum and zero first moment at this origin. Look for its **two** Fourier components at one and three cycles per eight transits with a common fixed shift.

On complete eight-slot blocks of observed minus calculated times, fit an intercept, slope and both sine and cosine at each frequency. Project each fitted harmonic onto the corresponding harmonic of the shifted pattern, dividing by the template harmonic's squared length. Try all eight circular shifts in training. Each projection should independently have positive sign in validation. A sinusoid at either frequency alone should predict zero on the other. Spot crossings, gravity and cadence aliases remain alternatives.

For both Kepler tests add signed patterns of 0.5 and 1 times each planet's early median single-event uncertainty to measured values, one system at a time. Repeat early sign or shift selection, require the injected choice to beat the unmodified survey winner and apply the late cuts. This conservative comparison holds competing forecasts fixed. Also check a pure single-frequency control for timing. These tests condition on catalog fits and flags. No passing result alone would identify technology.
