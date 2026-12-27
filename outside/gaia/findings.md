# Gaia sees the optical double wave at LHS 1817. The weaker infrared timing remains ambiguous.

**The nearest Gaia measurement preceded a W2 scan by 2.196 days.** Transit 99377756724306631 and scan 97686a in visit 11 were the [closest pair](nearest.csv). None of 116 G transit times was [within one day](within_day.csv), including the 20 rejected transits. The 2014–19 Gaia observations cannot show whether either star brightened during a particular WISE scan.

![Gaia coefficients at the two WISE peaks overlap in each band. The double-wave cosine at conjunction stays negative after subtracting the field star.](optical.png)

## One maximum per cycle

The [planned comparison](plan.md) used the [two WISE clocks](../../pair/clock/findings.md) together, allowing a sine and cosine at each frequency plus two terms at twice the orbital frequency. Each first cosine measures light at that clock's own predicted 2010 W2 maximum. Coefficients are in log flux times 100, close to fractional percentages. Errors describe scatter when omitting whole observing groups.

| Gaia band | 7.43827 h orbit | 7.45092 h seasonal alternative | Difference |
|---|---:|---:|---:|
| G | +0.452 ± 0.271% | +0.438 ± 0.267% | +0.015 ± 0.425% |
| BP | −0.278 ± 0.378% | +0.269 ± 0.486% | −0.547 ± 0.706% |
| RP | +0.460 ± 0.245% | +0.339 ± 0.229% | +0.122 ± 0.379% |

The [primary G comparison](results.csv) failed. The orbital cosine stayed positive on every [group omission](deletions.csv), but the seasonal alternative led in 9 of 18 omissions. Removing the densest group of 37 transits gave +0.400% versus +0.600%. Weighting transits equally gave +0.555% versus +0.052%, with a difference error of 1.064 percentage points.

Sensitivity was low. With a 0.5% double wave and group signs randomized, the [orbital criteria](injections.csv) passed in 19, 559 and 2,959 of 4,096 trials for added orbital signals of 0%, 0.6% and 1.2%. Adding 0.6% at the seasonal frequency instead gave zero passes. Even an optical counterpart comparable to the [later W2 projection](../../pair/color/findings.md) would often be missed. These simulations assume sign symmetry and preserve the original variability within groups.

## Two maxima per orbit

In a separate comparison each clock had its own first and second harmonics. Predicting withheld groups, the G root mean square error was **0.635% at the orbit, 0.824% at the seasonal alternative and 0.742% at the orbit with only the first harmonic**. The second cosine at conjunction was −0.559 ± 0.138%, negative on every deletion. The same prediction passed in BP and RP.

The [field star](archive.csv) also passed the double-wave rule in G with a much smaller cosine of −0.026 ± 0.019%. We therefore checked [89 paired transits](matched.csv) after seeing this result. Each pair was within 2.67 seconds. Of these, 75 contributed within-group contrasts. The [binary cosine](matched_results.csv) went from −0.612% to −0.561% after subtracting the field star's log flux. The two first cosines still overlapped. A common instrumental change at the comparison star's amplitude explains little of the double wave. The known [tidal distortion and spots](../../tides/findings.md) can produce optical variations. This comparison cannot assign a cause or unique clock to the infrared signal.

## Data and reproduction

[ESA Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) provided the photometry, previously used for a [flare check](../../chromosphere/README.md). We retained the original quality flags, converted each band's barycentric times from TCB to TDB and removed means within groups separated by gaps over a day. Of 96 eligible target transits, 81 in 18 groups supplied contrasts. Each group carried equal weight. The [velocity clock](../../epoch/findings.md) includes Gaia spectra and the instruments share observing times.

From this directory run `python timing.py`, `python compare.py`, `python matched.py`, `python verify.py` and `python plot.py` using [archived log fluxes](epochs.csv). Optional `python retrieve.py` rebuilds that file from [DataLink](https://gea.esac.esa.int/data-server/data) and the existing transit selections. [Verification](verify.py) uses explicit group intercepts and the separate [WISE frame times](../../phase/neowise.csv). We acknowledge ESA/Gaia and [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium).

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
