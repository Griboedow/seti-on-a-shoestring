# Which signals survive a detector check?

**27 December 2026** · [Project](../README.md) · [Independent telescopes](../outside/README.md) · [All results](../RESULTS.md)

**[Both targets have public precedents](../review/precedents.md).** We are treating these results as reanalyses. LHS 1817 remains the stronger observing target. Its large infrared variation in 2010 survives a different measurement of the images. A bad pixel undermines an apparent coincidence with two ground telescopes in 2015. At HD 139139 we can narrow down where the missing light might come from, but a local detector fault remains possible. Neither case establishes a sign of life or technology.

## LHS 1817

The red dwarf and white dwarf orbit each other in about 7.44 hours. We measured the light at 4.6 µm (WISE W2) by summing the image pixels and calibrating against stars in the same field. We kept the phase of the old peak fixed. A positive percentage means the object looks brighter at that phase than half an orbit later. It is half the fitted difference, relative to the mean.

| Evidence | What changed |
|---|---|
| [2010 image sums](detector/findings.md) | +3.80 ± 1.18% in March and +5.04 ± 0.35% in September. The modeled field response stays below 0.2%. September is stronger under a stricter frame veto. |
| [A second WISE detector](colors/findings.md) | A wave also appears at 12 µm. Predicting the individual measurements from W2 depends too heavily on one scan. Both detectors share the spacecraft. |
| [Two MEarth telescopes](night/findings.md) | On 24 September 2015 both saw the decline expected from other nights. The [first W2 exposure](visit/findings.md) has a missing pixel only 0.19 pixel from the star's center. The sign of the W2 change depends on aperture size. We drop this coincidence as evidence of a shared transient. |
| [Masks on 310 exposures](remnant/findings.md) | Excluding bad central pixels leaves 186 of 289 scans under the primary rule. The original four-group check loses coverage. The separate pooled signal weakens as the veto widens. The [field rank](attrition/findings.md) also falls. Before the veto none of 39 controls reached the catalog signal. Three did at 1.5 pixels and eight at 2 pixels. |
| [2014–24 image sums](direct/findings.md) | The pooled signal is +0.471% on 148 complete scans, about a tenth of the 2010 strength. Only four field stars passed the coverage requirement. The catalog and the direct measurement use the same exposures. |

The [choice of discarded scans matters](dilution/findings.md). Widening the veto from no cut to 2 pixels reduced the catalog projection from +0.639% to +0.191%. Only 14 of 8,192 random assignments within visits reduced it as much, under each of two methods. This ties much of the apparent strength to the flagged observations. Time sampling, intrinsic variability and detector bias could all contribute. **A weak residual is still plausible.** Among the direct sums with clean cores, extending the veto to 2 pixels left +0.416% on 127 scans.

![Aperture measurements of the weak wave and two opposite predictions for December 2027](direct/direct.png)

**Most useful new measurement** · Observe a full orbit near **19 June or 19 December 2027** with unsaturated infrared and simultaneous optical measurements, then repeat. The [two fixed clocks](direct/findings.md#when-the-predictions-disagree) then put maximum light nearly half a cycle apart. The possible 0.94 percentage point separation assumes stable phase and strength. A precise repeat could test the clock. [Stellar activity and thermal emission](../LHS1817.md) remain possible.

## HD 139139

[Rappaport et al.](https://arxiv.org/abs/1906.11268) reported [28 irregular K2 dips](../smear/events.csv) in a blend of two stars. Breakthrough Listen already lists the pair as [Exotica 697](https://seti.berkeley.edu/exotica/BL_Exotica_20E_Notes.pdf#page=207). The brighter star A saturates the central column. To see whether a detector effect or the fainter star B could explain the events, we tested what **other pixels** should have recorded.

* [Other rows and stars](neighbors/findings.md) fail to show the losses required by a uniform column offset or a fault common to bright stars across the same output. The uniform offset also fails for 27 of 28 individual events.
* [The image shape](host/findings.md) outside column 550 changes much less than expected for all 28 dips on B. The disagreement holds for [43 position corrections](position/findings.md) and all six sufficiently sensitive comparisons using observed stellar images. Only two of the eight images passed both sensitivity and full-image consistency checks. Individual dips on B remain possible.
* [The amount of light](light/findings.md) outside the column shows a deficit early and little late. The full sequence falls just short of the 99th percentile of the more complete timing comparison. The contrast survives [removing any two events](epochs/findings.md).
* [Repeating the measurement on 22 stars](transfer/findings.md) gives an ordinary median at the same early times. Within each campaign half the target's early deficit exceeds all 1,623 eligible shifts and the late deficit falls below all 1,605 trials with simulated A dimming. The combined test rarely detects a true switch. These checks use the same selected events and cannot establish a change of source.
* [Selecting deep individual events](selection/findings.md) can exaggerate the early deficit. Requiring similar total depths leaves a large mismatch early for a simulated column fault and late for a simulated loss on A. The original visual search cannot be replayed exactly.

![Location checks for star B and eight tests using real stellar images](position/position.png)

**Most useful new measurement** · Catch a dip from two independent cameras that separate the stars about 3.3 arcseconds apart, each sensitive to a few hundred parts per million over several hours. [SOHO observed three windows](../outside/solar/findings.md) but lacked that precision. A loss on A, a local detector effect and a mixture of causes remain open.

[Earlier assessment](../pair/README.md) · [Checks of five candidates](../five/README.md)
