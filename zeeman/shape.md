# An independent check of the spectral fit

Use the blue coefficients only, normalized to equal total G light. Estimate the white dwarf fraction by projecting the spectrum onto the line between the mean red star and the mean ordinary DA star. Weight by the scatter of the reference mixtures at 7.26%, adding 10% of the mean variance to each diagonal. Do not truncate negative estimates. Compare the remaining residual to held-out mixtures.

Use the same disjoint folds as the [field test](protocol.md). Count each pure red star once. The artificial mixtures reuse stars, so scatter describes a prediction error and cannot be divided by the square root of the number of mixtures. The target's catalogue colour is already known. The white dwarf temperature, activity of the red dwarf and Gaia calibration can all bias this estimate.
