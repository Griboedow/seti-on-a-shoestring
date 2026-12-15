# Can the two parties acquire the same slots?

The main forecasts were frozen before B/C scoring. This calibration plan follows inspection of the first A measurements. It is separate from testing the sky. All labels in this experiment are simulated.

## Aligned benchmark

Use every modeled visit. On each predicted slot choose a balanced random bit by a seeded fair draw. Decrease both log fluxes at that exposure by −log(1−d) for a one, leaving the following exposure unchanged. The resulting drop in the current increment and equal recovery in the next are exact for a single attenuated exposure. Try d = 0.5%, 1%, 3% and 10%. Also try a deterministic alternating sequence and constant ones at 3%. Keep all backgrounds. Measure the same two-flux event rule across all three visits. This is a gate for dimmings, not a way to distinguish data from a regular disturbance.

## Independent observations

Take the 16 first active stars and 16 first hosts by SHA-256 of the decimal TIC identifier among stars with usable engineering coverage in all three visits. Use both later visits. The sender sees the archived corrected flux, including its original noise. Use the same frozen library at both ends, and the same valid-cadence mask. Set d = 3%. For every transmitted slot draw one independent balanced binary symbol. Both sides start ready after nine pilots. The receiver gets the modified light curve plus independent Gaussian log-gain errors with standard deviations 0, 0.05, 0.25 and 1 times the calibration scale of the corrected-flux innovations on A. Pair the same errors at each nonzero scale by changing only their multiplier. Predict from the actually received past and follow the same nine-sample refractory rule. Do not repair disagreements by referring to true bit positions.

Report true slots, receiver triggers, intersections, erroneous decisions in the intersection and correctly read bits relative to all true slots. Decode at the known amplitude's log midpoint. With no added observation error the trigger times must agree exactly despite earlier modulation. Counts at nonzero noise quantify optimistic sensitivity to differences of observation. Real sender and receiver clocks, gain models, viewing geometry, sample integration, detector noise and availability can disagree more strongly. A flux perturbation is a simulation. The archival photometry has already undergone noncausal pipeline processing.
