# Does a pulsar go quiet at a plasma focus?

**No reciprocal reversal.** In 40 pulsars the dispersion measure (DM) in one receiver never predicted dimming in another strongly enough in both directions. The limiting factor was estimating the curvature of an electron column from three visits. Only **two pulsars** yielded any recovery of simulated screens in this experiment.

![Two-way sign-reversed rank correlations and recovery of a co-moving absorbing screen](lens.png)

## Measurements

The [prediction](plan.md) was a dark zone where a weak, one-dimensional plasma lens would ordinarily brighten a pulsar. Each receiver predicted the other's flux independently of its own flux estimate. The two directions still share the same sky. The 3,427 visit pairs produced 2,896 overlapping triples, split into disjoint earlier and later intervals before taking differences. Arecibo used 430 MHz with L band (16 sources) or L with S band (7). Green Bank used 820 MHz with L band (19). Two stars supplied two pairs of receivers.

* Only seven [receiver pairs](results.csv) met the DM agreement rule. The largest two-way score overall was 0.176 for J1453+1902, below 0.25. Its lower-to-higher prediction changed sign between halves. The smallest p was 0.03394 for J2234+0611, above 0.05/42. Its score was only 0.032. Reordering blocks preserves trends within each block and can shift the center of the reference. Neither [sensitivity check](controls.csv) produced a pass.
* In the **ordinary focusing** direction B1937+21 had p = 0.00134 at Green Bank. This missed the corrected threshold, the effect-size requirement and the DM agreement requirement. Arecibo gave p = 0.264. The measurements do not establish a lens.
* Of 512 [mock surveys](calibration.csv) with 90-day correlated DM and nominal measurement noise, one produced a false pass. None did with 360-day correlations plus annual variation. These are checks on two assumed fluctuation models. Multiple paths, annual motion, calibration errors and correlated profile changes can produce other behavior.

## What the simulation resolved

A sinusoidal sheet with a 240-day crossing time at 100 km/s has a period of 13.86 AU. The simulated peak lens strength was 0.10 at each pair's nominal lower frequency. This corresponds to different DM amplitudes across bands, from 0.000210 to 0.002554 pc cm⁻³. In only two pairs, both on B1937+21, were the typical absolute gain estimates and propagated errors from both DM records below 0.10. Many noisy estimates exceed unity, outside the weak approximation.

| Opacity coefficient γ | Transmission at the focus in the nominal low band | Recovered / 2,688 |
|---:|---:|---:|
| 0 | 100% | 0 |
| 0.5 | 36.8% | 28 |
| 1 | 13.5% | 59 |
| 2 | 1.83% | 127 |
| 4 | 0.034% | 157 |
| 2 with opacity shifted a quarter cycle | 13.5% | 0 |

At γ = 2, [recoveries](recovery.csv) were 64/64 and 55/64 for B1937+21 at Arecibo and Green Bank, and 8/64 for J1600−3053 at Green Bank. Each pair kept its original measurement errors and dates. Severe dimming could remove the visits needed for detection. Strong scintillation or a different lens geometry could also erase the relation. There is no useful limit here on the prevalence of such screens.

## Would the dimmed visits survive?

After the primary search we [specified a follow-up](visibility-plan.md) on those three sensitive pairs. All 76 archived wideband configurations apply a signal-to-noise cut of 25. We increased DM uncertainty as the signal faded, removed visits failing the cut and rebuilt all triple selections.

For γ = 2 the earlier 64, 55 and 8 successes fell to **53, 30 and 0** respectively. With increased DM noise alone they were 54, 30 and 0. At γ = 4 there were no recoveries at all under either adjustment. More extreme absorption can destroy the timing measurement needed to recognize it.

The original injections normalized each lens at a receiver-specific frequency. For **one physical screen** referenced to 820 MHz and the same 240-day period at both telescopes, γ = 2 gave 111/256 passes at Green Bank and 1/256 at Arecibo for B1937+21. Only that one passed at both sites. Across six periods there were five joint passes out of 1,536 at γ = 2. A one-year cycle yielded none at either site across all strengths, consistent with removing an annual term. These [simulations](visibility.csv) are conditional on what was detected in the first place.

## Additional literature check

After scoring, the literature service recovered enough to check the direct precedents in [J2051−0827](https://doi.org/10.1093/mnras/stab1811) and [B1957+20](https://doi.org/10.1093/mnras/stac3456). Both studies recover **ordinary** refractive intensity variations from DM during eclipses. Our question was whether dimming instead recurs at the expected focus, with each receiver predicting the other. The much slower sampling here limits that comparison.

## Reproduce

Run `python search.py && python verify.py && python figure.py` from this directory using the repository requirements. [Verification](verify.py) reconstructs all triple selections, both rank scores and all shuffled tails directly. It also checks sample rays with a bracketed root solver and numerical magnification derivatives.

The [reduced file](visits.csv.gz) keeps paired dates, observing parameters, DM, uncertainty and flux from clean wideband timing tables for all pairs with at least 36 visits. For the observation-loss extension run `python visibility.py` using [archived signal-to-noise values](snr.csv.gz). To rebuild both inputs first run `python reduce.py && python snr.py`. Source [NANOGrav v2.1.0](https://doi.org/10.5281/zenodo.16051178), [Agazie et al.](https://doi.org/10.3847/2041-8213/acda9a), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), 639 MB. Replaying the archive reproduced the reduced data and all result tables byte for byte.
