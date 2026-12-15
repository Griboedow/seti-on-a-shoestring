# False matches and recovery

For each of 4,095 trials, displace the second passage of every star by the same amount **on both halves of its path**. Draw offsets independently per star using the primary controls. Re-rank by approach, take twelve and repeat the departure test using the other shifts for each star. Count trials with any survivor. These overlapping windows estimate contamination, with no claim of independent trials.

For the 256 fixed controls, generate a different Gaussian noise series per star, smooth with σ = 3 minutes, normalize to unit RMS and add it before resampling. Use equal fractional amplitudes at both passages, scaled to 0.5, 1, 2 and 4 times the first approach's robust SAP noise from successive differences. Test each star against the original competitors. Recompute the shifted departure ranks. Also report sensitivity to a 4-minute offset in the second passage.
