# A duration impostor at the group boundary

We have examined the [first simulation](response.csv). At 20,000 electrons/s with 0.005-pixel jitter, 3,645 of 131,072 four-second half-depth events passed the two-second screen. Every one crossed a 20 s boundary inside a 120 s bin. That suggests a more specific diagnostic. This is a new receiver test, independent random draws only. The original survey cuts remain frozen.

Take a four-second rectangle crossing a fast boundary, with a ≥ b seconds in its two pieces. In the noiseless limit a ≥ 2 and b ≤ 2. At the boundary the darkest read on one side covers two seconds and the darkest on the other covers b seconds. Both disappear from the common slow bin. For the larger fast deficit

    L/D = [4 − (10/8)(a − 2)] / a = 6.5/a − 1.25.

The 0.65 cut requires a ≤ 6.5/1.90. Thus b/a must be at least 0.1692. The existing limit b/a ≤ 0.35 can admit these longer events. Crossing a 120 s boundary would keep the two clipped pieces out of the same comparison. For an isolated dip entirely in a fast bin, a 4 s duration gives at most 0.375.

## Prediction

Keep the existing [forward model](response_plan.md) and 35% rule as the baseline. Add a second filter with the maximum adjacent deficit reduced to **10% of D**. At the primary rate and default jitter, isolated source, require at least 90% retention of passing two-second total blackouts, and at most 10% retention of passing four-second half-depth events, at fixed fluence of two blocked seconds. Compare the filters on the *same* independently simulated draws, with 131,072 event starts per setting. Report all nine original scenes. This test is intentionally tailored to four seconds. Report three seconds at equal fluence separately. A failure at three seconds is informative.

Stress the conclusion with a linearly sloped ingress and egress each lasting one quarter of the total duration. Use a total width of 4 s with maximum depth 2/3 (two seconds of integrated loss). Check 2 s width with peak depth 1 (1.5 s of integrated loss) against its rectangular counterpart at equal integrated loss and 2 s width. Also try a steeper pointing error in a coherent oscillation instead of independent jitter. At the primary rate use 0.01 and 0.03 pixel RMS sinusoidal pointing on the x axis with periods 8 s and 28 s and random phases per window. Generate the complete ten-group window, retaining the pointing phase throughout including reference groups. Use 32,768 independent trials per shape and oscillation and 32,768 empty windows per oscillation to set scales. Hold motion on the other axis at zero. Such a camera can create a deficit unrelated to the occultation. No claim is made that this is a measured spacecraft motion.

Use the same [prior work](intake.md) on coadds and [TESS handbook §9.2](https://archive.stsci.edu/missions/tess/doc/TESS_Instrument_Handbook_v0.1.pdf) on jitter. We found no prior use of this adjacent contrast to reject the longer **negative** pulse at fixed missing fluence.
