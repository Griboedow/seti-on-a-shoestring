# Can a simultaneous spectrum identify a return to the same X-ray brightness?

**Prediction recorded before reducing these outbursts.** In GX 339−4 the
hard component should be stronger before a full outburst peak than after
it at comparable measured middle-band brightness. A fixed scalar threshold
should generalize to later outbursts, including a separate telescope's hard
band. Ask separately whether the same behavior is predictable from a
linear response to recent brightness.

## Prior evidence and selection

* [Zdziarski et al. (2004)](https://academic.oup.com/mnras/article/351/3/791/1051582)
  reported spectral hysteresis in GX 339−4. [The later joint monitoring study](https://doi.org/10.1093/mnras/sty2597)
  shows RXTE/ASM and Swift/BAT light curves. Both the known phenomenon
  and published event timings informed this selection.
* [Table 1 of the outburst study](https://doi.org/10.3847/1538-4357/abe134)
  supplies approximate times of five major peaks. [Kosenkov et al.](https://users.utu.fi/jurpou/wp-content/uploads/sites/1275/2021/10/2020_AA_Kosenkov_GX339-4_colors.pdf)
  describe the three intervening hard-only events, including the ambiguity
  of the 2008 rebrightening. [Alabarta et al.](https://academic.oup.com/mnras/article/507/4/5507/6352347)
  compare failed and full outbursts. We test transfer of a fixed reader at
  matched brightness, without predicting whether a new outburst will switch.
* The [repository's accretion study](../accretion/README.md) already used the
  same ASM file for periods and phase-dependent history. No earlier matching
  of outburst branches or BAT test was found. The [laboratory comparison](../circuit_memory/README.md)
  had a known coupling sweep. Here observed brightness is a proxy affected by
  spectral state. Equal brightness need not imply equal accretion rate.
* Prior inspection covered published light curves, archive headers, the first
  few BAT rows from 2005 and the earlier repository results. Do not select
  windows or thresholds from later hard-band performance.

## Measurements and labels

Use [NASA's definitive ASM colors](https://heasarc.gsfc.nasa.gov/docs/xte/asm_products_guide.html)
and the [Swift/BAT transient monitor](https://swift.gsfc.nasa.gov/results/transients/Transient_synopsis.html).
Use 3-day bins anchored at integer MJD 50100. ASM bands B and C are the middle
and high channels. Accept finite dwell rates, positive finite errors, at least
30 seconds and reduced chi-square 0–2. Use the median per band from six or
more dwells across at least two days. Estimate a rough error as 1.253 times
the root sum of squared reported errors divided by the dwell count. This is
a selection scale, without assuming independent systematic errors. For BAT
use the inverse-variance weighted mean of good (flag zero), finite 15–50 keV
daily points with positive errors and exposure, requiring at least one.
Preserve zero and negative hard rates and missing observations.

Use the following event windows in MJD, inclusive for bin centers. The
listed years label the events. For full events locate the maximum
three-bin running median of B within 75 days of the published anchor.
Require at least two finite bins in this median and a finite center.
For hard-only controls use the entire window for this search. Break ties
at the earlier time.

| Event | Window | Anchor | Role |
| --- | --- | ---: | --- |
| 1998 | 50500–51300 | 50873.5 | ASM calibration |
| 2002 | 52250–52850 | 52495.5 | ASM calibration |
| 2004 | 53000–53600 | 53303.4 | ASM calibration |
| 2006 | 53778–53886 | — | Hard-only control |
| 2007 | 53950–54449 | 54152.8 | ASM test and BAT calibration |
| 2008 | 54500–54749 | — | Hard-only control |
| 2009 | 54800–55049 | — | Hard-only control |
| 2010 | 55050–55700 | 55308.2 | ASM and BAT test |

1. Keep measured B between 10% and 75% of the event peak and at least
   four estimated errors above zero. This removes the top of the peak
   and unstable denominators. Require a positive peak, at least nine days
   from the peak, and B coverage in at least one of the preceding two,
   two of the preceding four and four of the preceding eight bins.
   The prior bins need only pass dwell quality. Do not select on hard flux.
2. Within each event match earlier to later bins, without replacement.
   Maximize the number within a factor of 1.10 in B, then minimize total
   absolute log difference. Use time order only to name the two sides.
   Drop pairs missing a hard measurement separately by instrument, never
   rematch them. Count strict-direction pairs where the mean B of the next
   four bins exceeds the preceding four on the early side and the reverse
   holds on the late side, requiring two measurements per side. These
   are a diagnostic. The primary labels are pre/post peak, not derivatives.
3. For each instrument learn the midpoint of the two training medians of
   hard rate divided by B. Classify above it as early. Pool matched training
   observations. Use ASM C for the first three full events and BAT only for
   2007. Also measure ordering within pairs with ties worth half, both for
   the ratio and the unscaled hard rate. The BAT/ASM ratio has instrumental
   units. It is not a calibrated photon spectral slope.
4. Fit ordinary linear models of hard rate to the same training points.
   Include an intercept and B alone, then separately add absolute date
   or mean past B over 6, 12 or 24 days. Select one lag by smallest pooled
   training squared error, shorter on ties. Use no response measurements
   from adjacent bins. Reapply the same median threshold procedure to
   each prediction divided by B, allowing reversed polarity in these controls.
   Also score the measured hard rate minus the lag prediction divided by B,
   using its own training threshold and the expected higher-early sign.
   Include B alone and absolute date alone as scalar controls with learned
   polarity. Never pass coordinates relative to the peak to a reader.
   Ordering each pair by its date is a trivial perfect oracle.
5. Freeze instrument calibrations before scoring. Require at least five
   matched pairs, 0.70 balanced accuracy and 0.75 correct ratio ordering
   in **each** ASM test event and the BAT test event. Separately require
   a gain of 0.10 over the best measured-brightness, linear lag or secular
   control and at least 0.70 balanced accuracy on lag residuals to claim
   information beyond these controls. Record strict-direction and tighter
   factor-1.05 results without rematching. Report the hard-only controls
   individually even when insufficient. Treat success there as evidence
   against specificity to full state changes.
6. No independent-bin probabilities. Selection uses the whole event, so
   the exercise is retrospective. The two instruments share a source and
   the same pair selection. Timing, a changing spectrum or ordinary delayed
   emission can create a loop. The study tests no transmitter, deliberate
   control, intrinsic chaos or energy benefit.
