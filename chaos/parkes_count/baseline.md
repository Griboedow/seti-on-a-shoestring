# Why did the displaced window anticorrelate with the pulse?

The [first comparison](agreement.csv) aligned the raw and plotted pulses very tightly. The +32 ms control correlated at about −0.35 with the plotted amplitudes. That missed the 0.15 absolute control limit, so the complete predeclared test failed. This follow-up will not change that result or refit the clock.

A 131.072 ms row can contain a bright pulse and some but not all of the +32 ms window and the two baseline regions. Subtracting the row mean changes each region by a different amount. Even a perfectly quiet off-pulse background can then appear to depend on brightness. The receiver's own baseline model, quantization and true emission away from the peak are other possibilities. [Published observations at 1.4 GHz](https://arxiv.org/abs/2109.08500) show nontrivial structure outside the main pulse.

## Fixed diagnostic after the first result

Keep the measured template, all raw indices and original amplitude offset. For the main and comparison gates compute the following linear measurements, without optimizing any correlations.

1. Reproduce the original statistic from the saved code sums, row means and off-pulse sums.
2. Omit row-mean subtraction while keeping the two baseline regions. Subtract this statistic from the original to isolate the exact numerical term contributed by the row means. Use both rank correlations and the additive least-squares slope against each published track. Verify the slopes add.
3. For each gate separately subtract the local mean of the template weights over every intersection with a recorder row. Normalize the resulting weights to unit length and apply them to the unsigned powers. This annihilates any additive constant per row, including the two baseline estimates. Confirm this by injecting different arbitrary constants into each segment. This matched filter sacrifices response to broad emission. Report the same on and off amplitude correlations with no new threshold tuning.
4. Insert noiseless unit-template pulses into otherwise empty rows *mathematically*. For each center compute the exact coupling of the pulse via row centering into the comparison gate. With row centering off, disjoint supports imply exactly zero. Check all centers and record the minimum, median and maximum. To avoid interpreting this geometric coefficient as a flux measurement, keep the unit template and the observed power analysis separate.

This is a numerical audit. A clean local control would strengthen confidence in the recovered count. It cannot certify absolute arrival times, rule out a signal in the inter-pulse region or pass the original frozen test retroactively.
