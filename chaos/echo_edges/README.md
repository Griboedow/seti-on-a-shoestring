# A shared fluctuation time can look like a clock

**A boundary test removed the smooth imitations in these simulations. It also rejected some real switching and accepted a deterministic counter without a message.** This is a receiver experiment on 1,440 fresh simulations using four previously observed OH spectra. There are no additional sky observations.

[The first detector](../drifting_echo/stress.md) tracked a moving delayed copy and found a preferred time over which its sign looked stable. Smooth fluctuations also have a characteristic duration. The [new prediction](protocol.md) is that a real clock should also tell us *where changes are allowed*.

For each of three stretches find the alignment in the first half, then take pairs of half-symbol averages in the second. Both comparisons below have the same separation in time.

| Pair | Independent rectangular signs | Smooth stationary fluctuations |
|---|---|---|
| First and second halves of one symbol | Positive correlation | Depends on correlation time |
| End of one symbol and start of the next | Approximately zero | The same expectation as above |

We compare the correlations, then check whether the sequence repeats at lags up to 16 symbols. The alignment alone is fitted on separate samples. The original acquisition can use the whole record, including the second half. Repeated stretches have fresh phase, noise and alignment but the same delay and rate. They share source statistics.

## What survived?

All rows below use a delayed path at 40% of the direct field amplitude with independent receiver noise. Each contains 96 trials. The table counts detector passes. The clock-free controls do not have a correct symbol duration.

| Simulated multiplier | Original detector | Also requires edges | Also rejects short repeats |
|---|---:|---:|---:|
| Binary signs on a chaotic reference | 83 | 76 | 76 |
| Binary signs on a random reference | 81 | 75 | 75 |
| Smooth phase only | 22 | 0 | 0 |
| Smooth Gaussian amplitude | 50 | 0 | 0 |
| Bounded smooth amplitude | 51 | 0 | 0 |
| Smooth sinusoid | 6 | 0 | 0 |
| Eight-step timer | 73 | 5 | 1 |
| Thue–Morse counter | 76 | 20 | 16 |
| Biased binary data, 80% ones | 25 | 14 | 14 |

The [full results](summary.csv) include a steady path and absent copies, both at zero final passes. At 20% and 80% amplitude the combined receiver kept 23/96 and 91/96 chaotic trials. For independent random innovations the corresponding counts were 21/96 and 88/96. The detector depends on shared field samples and abrupt switching. We see little distinction between the two reference generators. No absolute phase or independent transmitter clock was provided.

The counter outputs the parity of the number of set bits in its index. Its long structure fools a short periodicity check. A stream of genuine transmitted bits could contain the same sequence. In addition, a real message with biased symbol frequencies was usually missed. A phase constraint, a switching clock and an externally supplied message are three different claims.

Run `python verify.py` offline to check the [local pre-run hashes](plan.json), all [boundary decisions](trials.csv), ideal controls and 30 replayed examples. Run `python verify.py --all-trials` for all simulations or `python edges.py` to regenerate the tables. The required measured spectral inputs are in the [original echo study](../signed_echo/README.md). Randomized trials using a common field and receiver model are dependent. The scenario counts are not false-alarm probabilities for the sky.
