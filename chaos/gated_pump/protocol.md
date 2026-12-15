# Does an extra pump improve phase separation at the same gate voltage?

[Nosan et al. (2019)](https://doi.org/10.1103/PhysRevE.99.062205) measured a varactor resonator driven at frequency f with a second pump at 2f. A sinusoidal control voltage tunes the resonance. Their [Fig. 4, page 3](https://arxiv.org/pdf/1901.07764#page=3) compares pump on and off on the same circuit. They report strong slow hysteresis with pumping, a minimum around 12.5 ms, and an ordinary lag contribution at high speed. [Fig. 3](https://arxiv.org/pdf/1901.07764#page=3) also shows measured phase versus time at 67 and 2 ms with the pump on. These findings are known. Prior inspection also established that Fig. 4 contains vector square markers and separate curves. The plotted coordinates have not yet been reduced or scored.

The [circuit history study](../circuit_memory/README.md) used inter-site alignment over different coupling sweeps. The [energy calculation](../pump_budget/protocol.md) concerns a different, simulated system. Neither compares measured phase separation under identical gate excursions with the pump physically disabled. No duplicate test was found in the repository or a literature search for parametron phase switching and modulation. Freeze this plan before calibration and measurement.

## Prediction

At the same instantaneous gate voltage on opposite legs of a sweep, count a useful separation if the shorter phase distance is at least π/2. Define W as the total width satisfying this condition in the central −0.40 to +0.40 V of a ±0.45 V sweep. It may consist of several disjoint intervals. The criterion requires a phase margin, never the mere existence of a drawn loop.

* Predict W(on) − W(off) ≥ 0.10 V at T = 67 ms, but **less than 0.10 V** at T = 0.33 ms. Require both, even if all uncovered voltages are assigned against the prediction. Report the other three periods (12.5, 6.7 and 2 ms) as diagnostics, without choosing a more favorable comparison. Separately report the contiguous width including zero.
* Use the published settings of Fig. 4. Both panels have the same direct 50 mV bias drive, 2.2 V tuning, drive phase π/4 and gate excursion. The additional pump is 5 V in (a) and zero in (b). The gate is the command. No physical watts or joules follow from amplitude ratios across different ports.

## Reduction

Use the [arXiv PDF](https://arxiv.org/pdf/1901.07764), SHA-256 `e835739a35ca51974f8efcedb390eab51aaa8e86d8649cc1b34a989a36ca544b`. Keep source, renders and individual coordinates in ignored local storage. Read the centers of the bright square markers in page 3 Form /Im4. Do not mix in the continuous simulation strokes. Check panel, labels and period order against a rendered page. Use the labeled ticks to fit a linear voltage and phase scale separately in each panel. Offsets added for display cancel in phase differences.

Preserve drawing order within each measured series. Check that the gate coordinates trace continuous monotone legs with turns near the extrema, allowing plateaus from coordinate rounding and incomplete end legs. Verify that both directions are represented across the central range. Split at discontinuities instead of inferring direction across them. Do not use any time labels inferred from sample density. Reversing all points must leave the result unchanged. If direction is not recoverable, report the failure without assigning branches by phase.

Use 80 equal voltage bins, centers −0.395 to +0.395 V. For each center and leg direction take the phase at the nearest observed gate coordinate, with a maximum distance of 0.04 V. For repeats at that coordinate use a circular mean. Treat a missing leg or an undefined mean as uncovered. Compute phase differences modulo 2π. Multiply qualifying bin counts by 0.01 V. The contiguous diagnostic requires both bins adjacent to zero and stops at the first failing or uncovered bin on either side.

For sensitivity repeat on a 0.005 V grid, repeat using interpolation of unit phasors at bracketing coordinates (neither endpoint farther than 0.04 V), and vary the phase threshold to 0.45π and 0.55π. Report failures as well as successes. Check an ordinary lag explanation by retaining the measured pump-off panel at each rate. These plotted periodic responses do not establish randomized message decoding, independent trial counts, phase precision at low amplitude, or chaotic dynamics. Report only measurement resolution and conditional margins. No fitted decision or estimated bit error rates.

## Reproducibility

Save marker counts, axis calibration and aggregate bin margins for offline checking. Verify thresholds, counts and reversal symmetry, plus synthetic wrapping and incomplete coverage. Allow a full source replay against the pinned PDF. Do not redistribute artwork or time traces. Keep the substantive forecast unchanged after opening the panels.
