# Does another mission see warm light near HD 202410 B?

**A 600 K prediction comes close in two SPHEREx data releases. The agreement depends on how we estimate the star's own light.** With the planned stellar reference, B is brighter at 4.45–4.98 μm than all 20 comparison stars in both releases. With an alternative reference using G, J and H, it lands near the middle. Ordinary stellar colours, a faint blend and cool dust remain viable. No measurement identifies technology.

The target is [Gaia DR3 6790307118467895040](../companion/astrometry.csv), a red stellar companion 44″ from HD 202410 at about 65 pc. The [original WISE fit](../companion/findings.md) placed a 12 μm excess of about 30% close to B during one 2010 visit. We [predicted](protocol.md) what would appear in SPHEREx if all that light came from one persistent blackbody. **SPHEREx tests the shorter-wavelength prediction.** There is still only one direct 12 μm visit.

![Measured SPHEREx spectra of HD 202410 B, comparison stars and predicted 600 and 1000 K excesses](spectra.png)

## What matched the forecast

We measured 129 [spectral images](manifest.csv) of the field from April 2025 to October 2026. A total of 95 readings passed the main quality and wavelength cuts. We used the same reference stars in both releases. The table gives median relative fluxes above the empirical stellar spectrum at the actual sampled wavelengths. A separate [signed fit](faint_plan.md) keeps the position fixed with no brightness threshold.

| Interval and release | Main measurement | Signed fit | Predicted at 600 K | Predicted at 1000 K |
|---|---:|---:|---:|---:|
| 4.45–4.98 μm, D6 DR1 | +4.48% (35) | +4.02% | +4.53% | +11.65% |
| 4.45–4.98 μm, D6 QR3 | +3.65% (17) | +3.84% | +4.39% | +11.43% |
| 3.90–4.35 μm, D5 DR1 | +3.06% (31) | +3.27% | +2.33% | +7.61% |
| 3.90–4.35 μm, D5 QR3 | +2.10% (12) | +2.79% | +2.33% | +7.61% |

The D6 differences in DR1 and QR3 are +0.506 and +0.408 mJy. The conditional 600 K predictions are +0.525 and +0.517 mJy. The two well-sampled [DR1 observing periods](visits.csv) give +2.64% and +4.70%. Adding faint stars at [12 positions around the primary](mock_summary.csv) recovers the input D6 stellar flux with a median bias of −0.58% in DR1 and −0.25% in QR3. The simulation shares the profile model used for recovery.

Across the [20 omitted controls](loo.csv) the robust D6 scatter is 1.43%. Adding the 600 K component to each control left 9 of 20 as faint as B in DR1 and 5 of 20 in QR3. At 800 K the counts fall to one in each release, at 1000 and 1200 K to zero. The [simulations with B's measurement noise](tested.csv) show a similar pattern. The hottest persistent models overpredict the signal. A 300 K emitter would change D6 by only about 0.26% and easily escape this test. The W3 amplitude itself was selected as an outlier and may be overestimated.

## Why the agreement is ambiguous

B is bluer than the comparison stars and has about a tenth of their near-infrared flux. The main method scales the controls by 2MASS Ks and applies a colour correction from nearby dwarfs matched in optical colour and absolute Ks. The precision of B's own Ks is about 2% in flux. Systematic changes in the stellar reference are comparable to the inferred signal.

| Stellar reference | D6 DR1 | D6 QR3 |
|---|---:|---:|
| [Planned estimate](summary.csv) | +4.48% | +3.65% |
| Ten bluest controls | +4.10% | +3.48% |
| Match on J − Ks as well | +2.87% | +2.05% |
| Omit the colour correction | +0.64% | −0.16% |
| [G, J and H estimates combined](anchors.csv) | +1.04% | +0.23% |

The last check was added after inspecting the DR1 D6 data. Relative to Ks, the other three bands predict a slightly brighter B and slightly fainter comparison stars. This moves B from first to ninth and eleventh among 21 in D6. These alternatives have more scatter among the [controls](anchor_controls.csv). Neither method establishes the true stellar continuum at the required precision.

The [normalized D6 to D5 ratio](spx_ratios.csv) uses less information about absolute brightness. The measured rises of 1.38% and 1.52% compare with 2.15% and 2.01% at 600 K. Three of 20 ordinary controls rise at least as much. Three also remain this low after adding that thermal spectrum. A [fit allowing an arbitrary stellar scale](tilt_summary.csv) finds 0.45 and 0.87 times the predicted 600 K slope, with three and two ordinary controls as high. Different spectral sampling, stellar absorption and the different observing times of the detectors complicate this comparison. The [independent SpeX library](irtf_windows.csv) gives a spread in two-window colours larger than the effect of interest.

## Where could the light come from?

* **A neighbour 4.4″ south.** [Pan-STARRS1 and VISTA](neighbor.md) support a faint source there. The [deep WISE image](w2.md) suggests a flux around 0.8% of B at 4.6 μm, sensitive to the primary's halo. In SPHEREx, [two-source fits](pair_summary.csv) tied to A yield 0.37% and 0.05% of the D6 stellar continuum at this location. Allowing stellar profile shifts gives +1.03% and −0.59%. [Control stars](shape_summary.csv) show comparable profile residuals. The direction looks brighter than most rotations in D5, partly because other angles return negative coefficients. A weak contribution remains possible.
* **A source exactly behind B in 2010.** By the SPHEREx observations this source would be roughly 1″ northwest of B. The D6 [median displacement](spx_location.csv) relative to Gaia and A is (−0.044″, −0.003″) in DR1 and (−0.007″, +0.019″) in QR3, in east and north coordinates. Adding the 600 K signal at that old position shifts the fit by only about 0.04″. A small registration error can mimic this. A galaxy with strong emission features near W3 could contribute even less at the wavelengths tested.
* **Variability.** A [prediction using two reductions of WISE](motion.md) explained most of the apparent decade-long fading through position and calibration effects. In the [2010 visit](coeval.md), W2 and W3 change together in field-corrected two-source fits (correlation 0.795, 0/23 matched stars as high). The catalogue gives 0.607 and 6/23. Missing pixels near the stellar core in three W2 exposures and sensitivity to the fitting method limit this clue. The check uses the original W3 photons.

We tested these two spatial hypotheses by [injecting the 600 K spectrum](mock_location.csv) into 12 nearby patches in each release. At the southern separation, **all 12** yielded larger D6 shifts towards the extra source than observed, in both releases. At the much closer 2010 position, six and three respectively shifted as little as B. The 1000 K injections shifted farther than B in all cases. These tests use a common profile and overlapping sky samples. The southern test assigns the same extra flux as the at-star model. Explaining all the original W3 signal by leakage from that position would require an even brighter W3 source.

The most useful next observation would resolve the [moving star and its 2010 position](../companion/positions.csv) near 12.8 and 21 μm. At 600 K the original model predicts about **0.77 and 0.45 mJy of extra light**, respectively. A cool galaxy would be stationary. A source following B would still allow ordinary dust.

See [measurement details, references and reproduction](methods.md), [individual spectra](spectra.csv), [signed fits](forced_summary.csv) and [archive coverage](coverage.csv). The public forecasts preceded the SPHEREx downloads. The choice to emphasize 600 K among several forecasts followed the data.
