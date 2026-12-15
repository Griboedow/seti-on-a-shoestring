# Which brightness patterns depend on planetary transits?

**Six of eight matched stars lost their later memory score when we removed predicted transits.** For each of the six, removing windows at the published transit phase gave a lower score than all nine displaced masks. Five had previously beaten both the transition-preserving and spectrum-matched controls. Ordinary transits can therefore account for some apparently transferable structure even after those checks.

This retrospective test uses the [26 earlier memory crossings](../grammar_optical/old_B_controls.csv) in the 775-target development panel. The separate primary panel is outside this analysis. The archived [transit mask](../../facets/mask.csv) covered nine planets at eight of the 26 stars. The mask is restricted to the earlier orbit-frame sample. An additional metadata check against the [original query and response digest](../../facets/mask_source.json) found no further TIC matches among the 18 others in that snapshot. These 18 remain untested, including 11 of the 17 stars that passed both earlier controls.

## The later visit with the original predictor

Gains are the smaller of the corrected and raw aperture gains above a first-order predictor, less any positive sky gain, in bits per prediction. The cut is 0.025. Each shift moves the mask by an integer tenth of an orbit, from 0.1 to 0.9. The last column counts shifted masks still above threshold among those with sufficient data.

| Planet windows removed | Original margin | Primary masked | Chunks kept / original | Shifted passes / usable |
|---|---:|---:|---:|---:|
| WASP-121 b | 0.149 | −0.153 | 44 / 73 | 7 / 9 |
| WASP-19 b | 0.113 | −0.159 | 45 / 81 | 5 / 9 |
| WASP-18 b | 0.101 | −0.068 | 178 / 238 | 8 / 9 |
| KELT-14 b | 0.089 | −0.096 | 57 / 75 | 7 / 9 |
| TOI-1516 b | 0.141 | −0.156 | 16 / 28 | 8 / 9 |
| WASP-119 b | 0.037 | −0.131 | 24 / 34 | 6 / 9 |
| TOI-2267 b and c | 0.032 | 0.040 | 20 / 31 | 8 / 9 |
| TOI-2046 b | 0.071 | Insufficient | 3 / 18 | 0 / 0 |

All six losses meet the [selectivity rule](protocol.md). In aggregate 41 of their 54 shifted masks retained the crossing. WASP-119 b and TOI-2267 had already failed at least one of the earlier controls. For TOI-2046 b, every shifted mask also left fewer than eight intact chunks. We cannot judge its dependence on transit phase.

Removing the primary and approximate secondary windows together left four losses, one pass and three coverage failures. All four losses passed when we instead removed both quarter phases. In the first visit, primary masking left five usable records and all five fell below threshold. That comparison applies the saved predictor back to its training data. It supplies no independent confirmation.

## Interpretation and replay

Transit ingress and egress impose recurrent changes in brightness. The masks also remove surrounding data because the receiver needs 64 consecutive symbols. Some displaced windows overlap a transit, and the number of surviving chunks varies with phase. The shifted masks are correlated comparisons. The results link the score to a predicted time interval without isolating a unique physical cause. There was no search over fitted transit phases.

The [script](diagnose.py) aligns the retained exposures to the original barycentric TESS timestamps. It keeps the original gaps, fitted A tables, rank procedure and cuts. All eight fits used fixed cadence grids. Run `python diagnose.py` from this directory in the project environment to replay the light curves. Run `python verify.py` offline to check the [target summary](targets.csv), [208 visit and mask combinations](visits.csv), unmasked B scores, phase arithmetic and coverage. The optional catalogue audit runs when the original response is cached.
