# Can a turning component survive dilution by steady polarization?

**At 40% and 50% of a modeled component, subtracting the learned steady contribution raised detection from 0/24 to 24/24.** At one third it gave 17/24, missing the [predeclared minimum](protocol.md) of 18. At a quarter it gave 0/24. No unmodified pulsar signal passed.

![Comparison of accepted replays after subtracting the steady term and before subtraction. Periods of five, six and ten ticks fail the short-repeat check. A 31-tick cycle survives.](sensitivity.png)

## How the subtraction works

Vela's [position angle repeats](../pulsar_swing/README.md) at a given pulse longitude. The receiver averages the complex polarized fraction (Q+iU)/I over 32 earlier rotations. It learns from the **mixture** in every simulation. Multiplying that estimate by the current intensity gives the contribution to subtract. The total-angle comparison keeps the same direction correction, weights and decision rule, omitting only subtraction.

For residual angles q, a doubling fractional phase with an arbitrary binary sign predicts that 4qₜ − 2qₜ₊₁ will cluster around a fixed direction. The receiver learns that direction on the same early rotations. It needs no label sequence or mixture fraction. It tests adjacent pairs separately in two later groups at the supplied 16 µs grid. Each group must also show a shared residual between frequency sets, superiority to time reversal and low short-lag recurrence.

The [52 new rotations](intake.md) comprise 80–111 (A) and 144–163 (B) of the original 14.68 s Parkes file. Both follow receiver training on 48–79. There were [1,191 and 733 usable adjacent pairs](exposure.csv), with effective counts of 885 and 586. All 52 rotations contributed. No product crossed a pulse boundary.

* **Unaltered sky.** The training concentration was 0.044 against a minimum of 0.10. Forward projections were 0.011 and 0.052 against 0.12. Both were weaker than the corresponding reverse magnitude.
* **One-third replay.** All 24 placements passed A. The seven misses in B all fell below 0.12. Five also missed the 0.08 margin over reversal. The [median projections](metrics.csv) were 0.238 in A and 0.137 in B.
* **Measured noise.** We changed only a modeled term S, adding f S (exp(iφ) − 1) to the observed polarization. This preserves the entire measured deviation from S. When that deviation was replaced by a measured off-pulse blank, even 20% passed 24/24. That favorable comparison omits on-pulse variations and model errors. S uses noisy intensity and a profile learned from 16 other rotations. Its fraction is neither a measured decomposition of the source nor a transmitter power fraction.

## What can imitate it?

At half contribution, independent random phase, centered PSK, unrelated labels between frequency sets, isolated two-cell fragments and a smooth sine gave [zero joint passes](results.csv) in 24 placements each. All three short cycles of length 5, 6 and 10 carrying new signs passed 24/24 before the recurrence check. Squaring the residual unit phasor removes the signs and exposed all three cycles in every placement.

**A 31-tick cycle still passed 24/24.** Its median correlation at lag 31 reached 0.651 and 0.515, compared with about 0.039 in both groups for fresh trajectories. Lag 31 was a diagnostic outside the fixed veto range. Alternating signs with genuine fractional doubling also passed 20/24. The test can detect an angular constraint without establishing chaos or reading information. All replays share one background, calibration and site.

## Reproduce

Run `python -B verify.py` with NumPy to check the [inputs](intake.json), [implementation](implementation.json), [measurements](measurements.json) and [results](results.json), then repeat every decision and independently verify the harmonic formulas and the untouched residuals. Use `python -B figure.py` with Matplotlib for the plot. [Metric rows](metrics.csv) give medians across placements, counts for decision fields and the most frequent maximizing lag.

Data derived from [CSIRO Parkes P1009](https://doi.org/10.25919/5cd2a7f6e410f), copyright CSIRO 2019, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [same reduction and calibration](../pulsar_swing/data.md) supply two sets of 29 channels near 2304 MHz. These are relative instrumental Stokes measurements. The [compact profiles](profiles.npz) preserve intensity, Q+iU, a blank, flags, original rotation numbers and center indices. The [range manifest](ranges.json) includes a shared header and two shared metadata blocks. The other 60 pieces required 836,952,384 new bytes. The verifier checks byte-level separation from all earlier science windows. Run `python -B acquire.py` with Requests and Astropy to retrieve missing ranges into ignored scratch, then `python -B verify.py --raw` to repeat the reduction offline.
