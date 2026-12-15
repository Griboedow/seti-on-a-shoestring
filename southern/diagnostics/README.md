# Does the Fomalhaut minimum follow the frequency drift?

**A fixed pattern in the receiver channels does not account for the whole minimum. The surviving part is also what we expect when we select a low score from the same noisy data.** This retrospective check uses only the first 15 integrations of the 25 original pairs in the two [forecast bands](../forecast.csv). It has no new observations. It never uses the sixteenth integration.

## Remove an arbitrary fixed spectrum

The predicted line moves across 9.1 to 26.8 native channels during a scan. For each scan and motion, divide the raw powers by a single gain per integration and by a common smooth spectrum (2,049-channel mean of the time average), then subtract one. This bypasses the [original](../../eight/stack.py) 512-channel scale estimates, clipping and multi-stage standardization. The largest power in these analysis windows was 1.71 times the mean. A [much larger spike](spikes.csv) in ten wider cutouts stayed at 3,395,812,500 Hz throughout all 15 integrations. It was at least 96,976 Hz from the predictions, outside these narrower windows.

Let H be the moving template with unit area per integration, using the original 0.8-channel Gaussian, sweep and linear interpolation. Let B be its time average at each receiver channel, repeated in every integration. For fractional power Y the fitted areas are

- full = ⟨H,Y⟩ / ⟨H,H⟩
- moving = ⟨H−B,Y⟩ / ⟨H−B,H−B⟩
- static = ⟨B,Y⟩ / ⟨B,B⟩

The moving numerator is exactly unchanged by adding any time-independent spectrum to Y. This discards 18% of the template's squared norm on average. It leaves time-variable interference and gain errors possible. The reversed control pairs the same frequencies with the integrations in reverse order after removing the static component.

Average scans within date, then dates and bands equally. Keep the two physical hypotheses separate. Use the zero-offset norms for every control. The table gives deviations from the mean of 25,600 off-center controls in units of their standard deviation. Controls are spaced by 7 Hz out to ±89,600 Hz. These are descriptive scales of variation, with no global significance assigned.

| Motion and direction | Full | Moving | Static | Moving, time reversed |
|---|---:|---:|---:|---:|
| Inertial, target | −3.55 | −3.54 | −0.57 | −0.15 |
| Inertial, reference | +1.34 | +1.53 | −0.00 | −0.70 |
| Inertial, target minus reference | −3.45 | −3.59 | −0.40 | +0.38 |
| Compensated, target | −2.22 | −2.47 | +0.08 | +1.54 |
| Compensated, reference | +1.25 | +0.77 | +1.30 | −0.10 |
| Compensated, target minus reference | −2.46 | −2.29 | −0.82 | +1.15 |

The inertial moving target scores in the two bands separately are −2.43 and −2.57. The [fitted areas](components.csv) are fractional power integrated in native channel units. An area of −0.029 channels is not a 2.9% dip in every channel. See the [scan estimates](scans.csv).

## What did the second reduction add?

For each motion we compared the moving coefficient with the original mean score across both bands and time splits. At the lowest 1% of control offsets by original target score, **all 256 of 256** had negative moving coefficients in each motion. For the inertial hypothesis 180 remained below −2 control standard deviations and 144 became nonnegative under time reversal. These are separate counts. The target correlations with the original score were 0.887 and 0.877. A [linear regression](selection.csv) on the off-center controls predicts most of the surviving deficit. The residuals at zero offset are −1.02 and −1.48 residual standard deviations respectively. A regression in a sparse tail is approximate.

This behavior has a simple explanation. For equal-variance white noise the full estimate is a weighted sum of two uncorrelated projections. Selecting an extreme full estimate also selects a large moving component. The difference between the moving and static area estimates has zero covariance with the full estimate and zero expectation for the assumed line. Its observed target values are −0.99 and −1.10 control standard deviations. This test gives little leverage against selected noise. The two reductions cannot be counted as independent detections.

## Physical interpretation

The [Green Bank anchors](../../network/selected.csv) passed the [sparse comparison-frequency filter](../../network/filter.py). Their measured drifts were +0.010 and −1.478 Hz/s. The inertial predictions were −0.096 and −0.106 Hz/s. A geocentrically compensated signal would retain the site's rotational drift of approximately −0.118 and −0.131 Hz/s. Neither clock explains both original hits. The Parkes predictions for the two frames differ by 342–518 kHz. A single narrow feature cannot fill both roles.

A real absorption signal requires a background. For scale, take a hypothetical 0.6% loss of total power in a spectral bin. For unpolarized radiation an ideal 64 m dish would need at least 5.15 mJy of missing flux per kelvin of system temperature, from 2 k ΔT / area. For a uniform background as bright as the entire system temperature, perfect absorption requires solid angle at least 0.006 λ² / area, a disk of radius 14–16 arcsec or 108–120 AU at 7.68 pc. A fainter diffuse background requires more area. A brighter compact source changes this estimate. Three channels span only 0.74–0.82 m/s in Doppler velocity. These illustrations assume total-power linearity and supply neither a calibrated flux nor a measured linewidth. A passive screen cannot remove receiver noise.

A stronger test would fix one motion, frequencies, sign and line shape before independent observations at different projected velocities. Record simultaneous sky references, measure the continuum and system temperature, map the feature across the beam and change the tuning so that the prediction crosses different electronics. Similar deficits in another telescope at the predicted sky frequencies would carry more weight than further rearrangements of these rows.

## Reproduction

After the parent [forecast](../forecast.py), [cutout](../download.py) and [early and late reductions](../search.py), run `python moving.py` and `python scale.py` in this directory. The scripts use local files only, with NumPy, pandas, SciPy and Astropy. Input sources and observing conventions are in the [original protocol](../protocol.md). The [separate follow-up](../deficit_plan.md) is outside this audit.
