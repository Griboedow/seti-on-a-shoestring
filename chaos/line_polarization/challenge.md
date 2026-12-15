# How often would the receiver see a real switch?

This supplements the original [control plan](protocol.md) after scoring the sky. All inputs are the three earlier [2016 development stretches](../drifting_echo/README.md), excluding the new test voltages. These controls are measurements with additional simulated phase or gain.

Use 16 trials per width of 8, 16, 32 and 64 integrations. For each placement carry the same clock through blocks 16, 48 and 96 with a new random phase origin per trial. Give both spectral lines the same piecewise constant multiplier on the second receptor. One family uses independent random signs. Another takes signs of successive iterations of x ← 1 − 2x² from a cosine-distributed initial value. This expanding map produces unpredictable-looking test data. These are symbol generators, not a physical model of the emitting cloud. Their binary statistics may be indistinguishable. Try ±15°, ±30°, ±60° and ±90°. At zero added modulation different trials would return identical data, so evaluate that case just once.

Additional tests use the same random signs and ±90° scale except where stated.

* For a receiver fault apply exactly the same phase rotation to the comparison bands too, including the offset pointing. Its timing relative to the pattern is arbitrary. Unpolarized light may hide a receiver fault.
* Move the phase origin in both later stretches by one quarter of a symbol, leaving the trained receiver unchanged.
* Use an alternating timer, then a deterministic four-step pattern with two high and two low. Neither carries external data.
* Replace rectangular states by a sinusoidal phase drift with period four symbols, then by a smooth unit-rms Gaussian variation with smoothing width half a symbol. There is no digital data boundary.
* Replace phase by a common gain 1 ± 0.3 on the second receptor alone.

Run the frozen test on each trial. For speed, omit the shift ranks whenever the other conditions already exclude a pass. Record the width and origin chosen on A and demand the true width plus a circular origin error no larger than one eighth of a symbol to count a correct clock. Report detector-only and correct-clock recoveries separately. As a conditional label test for phase switching, combine the two projections after centering at the A levels, with one sign orientation chosen using the A labels. Compare complete B and C symbol decisions with their actual labels at the center of the fitted cells. Only report bit errors for accepted, correctly timed trials. Labels and phase are known to the evaluator. Neither is used in the detection test.
