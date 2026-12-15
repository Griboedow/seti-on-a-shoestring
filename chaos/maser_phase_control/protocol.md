# A narrow-band retardance forecast with two flanking references

After the [survey](intake.md) only the time-averaged fine spectrum of W3 A was inspected. The four bins at offsets −20 through −17 from positive baseband Fourier index 4014 have high cross-hand coherence, roughly 0.77–0.84. Both flanks remain polarized. Use the same raw data as the previous [two-transition search](../polarization_angle/README.md). No earlier analysis measured the fine-bin phase trajectory studied here. This local record precedes that score. It uses no external timestamp.

## Observable

In a group of transforms form c = mean(X Y*) in each bin. Normalize a nonzero complex number to unit modulus with u. For each of the four central bins k use

```text
q(k) = u(c[k−4]) u(c[k+4]) conj(u(c[k]))².
```

If X and Y have any complex diagonal gains constant over this group, then c transforms by gX conj(gY). Any gain amplitude cancels. If its argument is affine in bin index, including a common cross-hand phase and an instrumental delay, the three phase factors cancel exactly. A phase θ added to **Y at the center only** multiplies q by exp(2iθ). The observable measures retardance modulo π in a particular linear feed basis. It is not a sky position angle. Spectral curvature in the instrument, leakage, changing response inside the group and unresolved polarized blends can imitate or obscure a relative rotation.

Use disjoint triples with centers at offsets −20 and −18 for set 1, −19 and −17 for set 2. Thus all twelve bins are used once. Keep the two sets separate. Repeat on the same pattern translated by −128 bins and at the same frequencies in HIP9480. Verify the earlier headers, packet advances and range digests. Require all twelve W3 mean coherence magnitudes ≥0.30 and center power at least twice the translated control in every stretch. No later reselection.

## Calibration and clock

Average four successive 8192-sample transforms, an integration of 11.185 ms. Use the first 96 integrations of A as a steady calibration, independently for each pointing and region. From the mean cross products there compute q₀ for each triple. Leave those integrations out of the search. Use the nominal 16-integration symbol duration (178.957 ms). At this cadence each cell has 64 complex pairs per bin and each recording yields at least 55 full cells.

Compare two orders of operations. The **long** receiver forms q from the mean cross products over a whole cell. The **short** receiver forms q every four transforms and averages those unit phasors over the cell. Multiply each q by its conjugate calibration phasor and sum within each disjoint set. Its inferred angle is half the argument. Each receiver tries the 16 possible origins on the remaining W3 A integrations, maximizing the covariance of sin(2θ) between the two sets. Take the first maximum. Freeze the origin, advance it by the exact sample displacement to B and C and keep only complete cells. Neither the trajectory nor an absolute oscillator phase is extrapolated across gaps. Use the same timing on both controls.

## Prediction

One possible controller selects a continuous angle θ = 45° x each symbol with x′ = 1 − 2x². See the [analog-map derivation and stochastic mimic](../phase_magnitude/protocol.md). Clip the inferred normalized angle at ±1. Predict the sign of the other set one and two cells ahead by applying the map once and twice, respectively. Test both directions. Require all of the following in A, B and C for the same receiver.

- At least 55 full cells, ≥20% minority in the measured and forecast signs in each direction and horizon, and the spectral cuts above.
- ≥70% simultaneous sign agreement and a lead of ≥8 percentage points over each control at that same origin.
- Mean accuracy across the two directions of at least 60% at **each** horizon, exceeding the mean independent-sign expectation with the observed marginals by ≥5 percentage points at each horizon.

No time scale, phase offset, direction or map parameter is readjusted on validation. Common underlying emission and instrument behavior can couple the two disjoint sets. These are engineering cuts, without a survey false-alarm interpretation.

## Sensitivity

Replay unknown integer clock origins with the same packet timing on the measured recordings. Apply specified rotations after channelization. Repeat acquisition and validation. Count full passes, clock errors and sign recovery separately. Use the same random placements across receivers. Include an independent angular process, a one-step stochastic mimic, a counter, common receiver phase and delay, and an instrument change confined to the center. Examine sensitivity to dilution by a stationary blend. Retain the controls as observed unless explicitly modified. These conditional simulations cannot test the actual controller, its energy cost or the origin of a frequency-local defect.
