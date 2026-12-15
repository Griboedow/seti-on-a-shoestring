# Can a single channel reveal repetition in an actual chaotic link?

**In one experiment the transmitter decisions alone gave the correct 50-bit period. In the other, neither individual channel gave the 100-bit period.** The decisions made after subtracting the two analog signals recovered both periods. Searching for an exact message and searching for a repetition leave different opportunities for a distant observer.

This is a retrospective test on [Spitz et al. (2021)](https://doi.org/10.1038/s41467-021-23527-9). We already knew the repeated command lengths from [the extraction](../qcl_bits/sources.md). The [fixed lag search](protocol.md) takes a binary time series, without the message, its length or its starting phase. It assumes the individual bit clock and thresholds were supplied. It cannot say whether a remote telescope could obtain them.

| Published track | Decision errors | Best lag | Runner-up | Rank of best among searched lags |
|---|---:|---:|---:|---:|
| 791 cells, transmitter | 171 | **50** | 100 | 0.001 |
| 791 cells, receiver | 212 | 100 | 50 | 0.001 |
| 791 cells, difference | 56 | **50** | 100 | 0.001 |
| 191 cells, transmitter | 86 | 37 | 86 | 0.127 |
| 191 cells, receiver | 75 | 113 | 30 | 0.803 |
| 191 cells, difference | 12 | **100** | 44 | 0.001 |

We counted how often any lag after reordering eight-cell blocks scored at least as highly as the actual best lag. The rank includes the observation and 999 permutations. The 791-cell receiver preferred twice the actual period. The mismatch panel also found lag 50, exactly at the 0.010 criterion for its difference track, despite 52/191 decision errors. The extracts and mismatch share intervals with the longer experiment and have [known consistency issues](../qcl_bits/sources.md).

In a [sensitivity check](summary.csv), the observed errors were applied to 32 other repeated words of the same length and balance. The transmitter track gave the exact period 32/32 times in the longer experiment and 0/32 times in the shorter one. The difference gave 32/32 in both. When each successive word was independently shuffled, at most one of 32 trials per channel produced any qualifying lag. The trials reuse the same errors. In a physical system the error pattern can depend on the command.

**The two records differ in more than the sign of synchronization.** One spans almost sixteen repeats and the other less than two. The messages also differ in balance and error patterns. A short sequence of decisions can obscure the cycle even in a real communication experiment. Conversely, an ordinary periodic source can be very easy to find. A recovered period alone cannot identify a chaotic transmitter.

Run `python verify.py` here to check the [observed peaks](observed.csv), the [design lock](plan.json) and direct comparisons against the FFT. Run `python verify.py --all` to recompute the [384 replays](sensitivity.csv). The [source attribution and CC BY 4.0 terms](../qcl_bits/sources.md) apply to the derived material.
