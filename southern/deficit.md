# Can a missing line be a signal?

**The dip missed its follow-up threshold.** It also appears much too large to represent absorption of ordinary starlight from Fomalhaut. A fluctuation or a measurement effect is more plausible.

![The low point at zero offset and the last integrations viewed separately](deficit.png)

## Why we took it seriously

The [emission search](findings.md) specified two exact harmonics and two frequency corrections. In the first fifteen integrations of each scan all eight scores at those harmonics were negative in the star pointings, taking both time splits and both motions separately. All eight reference scores were positive. At the exact frequencies the average contrast was fourth from the bottom in a grid of 142,857 common offsets. The average target score was third from the bottom. A [fixed receiver track](deficit.csv) gave the opposite sign.

This question was prompted by those scores. There were many opportunities to notice patterns in this project. The grid oversamples the data, the two halves share observing conditions and the two motions use **different physical frequencies**. A joint dip has no simple interpretation as one line. The grid rank is not a discovery probability.

## One additional prediction

The [signed test](https://github.com/Griboedow/seti-on-a-shoestring/blob/741b5f8/southern/deficit_plan.md) was fixed before opening the final integration at either band. We corrected the paired sample count from 24 to 25 before retrieval. Both short files were already outside the original matched sample. We kept every pair. The last 18.25 seconds of each observation share the instrument and observing conditions of the other fifteen integrations.

| Diagnostic | First 15 integrations, retrospective | Last integration, previously unused |
|---|---:|---:|
| Lower rank of target score | 3 / 142,857 | 20,449 / 142,857 |
| Lower rank of contrast | 4 / 142,857 | 15,983 / 142,857 |
| Contrast in units of scatter across this grid | −4.04 | −1.22 |
| Fraction of offsets with contrast at least as low | 0.000028 | **0.1119** |

The target score stayed negative, but 11.19% of control offsets gave at least as low a contrast. The fixed requirement was at most 5%. The inertial model alone gave 8.60% and the compensated model 36.16%. We did not move the central frequency to improve the result.

The last integration had only one fifteenth of the original exposure. For a rough sensitivity check we subtracted synthetic line profiles in the target spectra, at new randomized grid positions shared between the two bands. With depth 0.25 in integrated units of one channel's scatter, the joint test recovered 6 of 48 signals following the inertial model alone, and 12 of 48 when we inserted dips in both frames. At depth 1 the counts were 31 and 47. Two of 48 zero-depth controls passed. These [injections](notch_sensitivity.csv) were batched and use the uncontaminated grid as the reference. They quantify sensitivity under those choices. The follow-up cannot exclude a very weak dip.

## Does actual power go down?

A separate [native-channel calculation](raw_check.py) used straight lines between the public predicted frequencies at the ends of the first fifteen integrations. It averaged three central channels against 768 side channels, with no matched filter, date weighting or clipping. The greatest difference between the straight line and recomputed frequency was 0.17 Hz, compared to a 2.79 Hz channel. In the original target rows the three-channel averages were **0.60% below** the side channels for the inertial motion and **0.32% below** for the other motion. The references were 0.35% and 0.18% above. This reproduces the sign in the same noise realization, without showing that it is celestial.

A [second reduction](diagnostics/README.md) removed the time-independent spectrum of each scan and retained a dip on the moving tracks. However, the two reductions share random fluctuations. All 256 of the most negative control offsets in the original reduction also remained negative in the second one for each motion. Accounting for this dependence reduces the additional discrepancy at zero to about 1.0 and 1.5 residual standard deviations.

A physical absorber can at most remove the incident flux from whatever it covers. Using the [nominal Parkes system-equivalent flux density of 34 Jy](https://seti.berkeley.edu/listen2019/BL1327stars.pdf#page=2), the individual band and motion deficits would correspond very approximately to **81–260 mJy**. This assumes stable linear gain and treats the power difference entirely as missing sky flux. These data are not flux calibrated.

For comparison, a uniform Rayleigh–Jeans disk of [diameter 2.223 mas and temperature 8,590 K](https://iopscience.iop.org/article/10.1088/2041-8205/754/2/L20) contributes only **0.22–0.28 microjansky** at these frequencies. This estimates the stellar photosphere. It does not model nonthermal radio emission. Even removing the whole thermal disk would fall short by more than five orders of magnitude.

We also checked the [VLASS first-epoch 3 GHz component catalog](https://doi.org/10.3847/1538-4365/ac05c0) around the expected stellar position. The nearest listed component is about 5 arcminutes away. All ten entries within 12 arcminutes give a combined 49.3 mJy even including flagged and duplicate rows, using their tabulated integrated fluxes and no beam attenuation. The main sample gives 22.7 mJy. This is a scale comparison, not a bound on total sky brightness. The catalog is from another epoch, can miss extended or transient emission and does not include receiver noise. The observation does not support a dark transmitter or an occultation of the thermal star.

## Audit trail

- [Scores](deficit_scores.csv), [dates](deficit_dates.csv), [ranks](deficit.csv), [array hashes](manifest_last.csv).
- [Raw measurements](raw_measurements.csv), [band profiles](raw_profiles.csv), [summary](raw_summary.csv), [individual injections](notches.csv).
- [Continuum budget](continuum.csv) and [VLASS rows](vlass.csv), queried from [VizieR](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/255/30?format=html).
- After the [primary reduction](findings.md), run `python last_row.py`, `python deficit.py`, `python raw_check.py`, `python notches.py`, `python continuum.py` and `python figures.py`. The final integration was used at 3,427 MHz earlier for an unrelated [clock test](comb.md), outside both of these lower-frequency windows.
