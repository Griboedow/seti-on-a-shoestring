# A bright burst can lose a phase reference

**The independent recovery prediction failed.** In FRB 20190617A all 24 two-sector replays found the right order in the early interval. None held it in the later interval. Replacing the varying direction by a fixed one at the measured amplitudes and adding a measured blank produced 24/24 recoveries. No unmodified burst acquired a grid.

![Native polarized signal levels and relative position angles in two interleaved frequency sets. FRB 20190617A shows a common change in position angle.](profiles.png)

## Two tests of a carrier without pilots

The [Nançay study](../bright_grid/README.md) recovered a simulated sector grid on three bursts from the same object. Here each CHIME sightline starts from scratch. One sample lasts 2.56 µs. Its phase is the argument of Q+iU, twice the polarization position angle. The [sector model](../sector_reference/README.md) puts a doubling fractional coordinate inside one of M equally spaced sectors. At the correct order, pair and triple products remove the payload and should predict a common reference. A second family of [small-command tests](transfer.md) uses three or four phase readings on the original clock.

We [chose](selection.md) one development and two validation events among 140 using only catalog quantities. Before analyzing angles we fixed the [receiver](protocol.md), [exposure](masks.json) and [input digests](before_angles.json). FRB 20190423A had no simultaneous interval in all 590 good channels. The all-channel test there is **unavailable**. The [separate reduction](partial.md) uses 532 channels selected by finite time support alone. It cannot rescue the original prediction. FRB 20190411C remains in reserve.

| Event | Status | Channels even / odd | Effective triples early / late | 2 sectors | 4 sectors | 8 sectors |
|---|---|---:|---:|---:|---:|---:|
| 20190624B | Development | 346 / 351 | 58.9 / 104.7 | 24 | 0 | 0 |
| 20190423A | Secondary only | 269 / 263 | 248.3 / 521.2 | 24 | 24 | 0 |
| 20190617A | Validation | 377 / 386 | 319.3 / 384.2 | 0 | 0 | 0 |

Counts are exact order recoveries in [24 paired trials](trials.json) rotating the entire measured complex polarization, including its angular residuals. The same amplitudes, timing and angular errors recur in all trials. At the injected order the one- and two-step products cancel the added fractional rotation up to a constant origin. Repeated counts therefore cannot be treated as independent realizations of the sky.

For FRB 20190617A the weaker two-step projection at order two fell from +0.341 early to **−0.613** late, below the required +0.18. Even so, late sector assignments agreed between the sets on a median 95.8% of weighted samples. Both can follow the same changing polarization and lose the original orientation together. With the simulated label shift supplied, both were correct on 83.0% of retained late samples and 57.9% of all scheduled late samples. The profile shows evolution within the selected window. This comparison alone cannot assign it to emission, propagation or calibration.

The fixed-direction plus blank control recovered orders 2, 4 and 8 in 24, 24 and 0 trials on that event. Independent 1° errors recovered all three 24/24. Unrelated fractional positions, a single sector and unrelated labels never transferred at the inserted order on any record. A periodic 31-step table with an advancing counter passed 24/24 for every event and order. The [native, blank and reversed searches](sky.json) acquired no early order from 2 through 16.

## Small phase commands

At ±5.625° in Q+iU, negative doubling gives a predicted ±22.5° change of `2q₀−3q₁+q₃`. The next table uses both signs on each retained late packet and counts a success only if **both** frequency sets are correct. Passive rotation uses the same actuator limit. The final two readers need all four readings and use a slightly different subset.

| Event | Three reads, early / late packets | Negative doubling | Passive | Four-read reversal | Positive gain 4 |
|---|---:|---:|---:|---:|---:|
| 20190624B | 15 / 39 | 80.8% | 61.5% | 69.7% | 59.2% |
| 20190423A | 77 / 176 | 66.5% | 46.0% | 65.6% | 48.3% |
| 20190617A | 131 / 147 | 67.7% | 43.9% | 66.4% | 48.6% |

The first event lacked 24 early packets. On the primary validation burst the negative multiplier gained 23.8 percentage points over passive but missed the required 90% accuracy. The four-read positive model missed 80%. Neither the [three-read](three.json) nor [four-read](four.json) sky rule passed. Both detected 0/64 measured-background insertions on each supported record versus 64/64 with independent 1° errors. None of the [adjacent packet](../gap_bridge/README.md) primary tests passed on either supported burst, including 0/64 random messages on each measured background. The [complete results](bridges.json) distinguish unavailable checks from rejections. A null result where injected structure also fails has little exclusion power.

## Data and reproduction

Data from the [CHIME/FRB Collaboration](https://chime-frb.ca/catalogs/basecat1), [Baseband Catalog 1](https://arxiv.org/abs/2311.00111), [Pandhi et al.](https://arxiv.org/abs/2401.17378) and [CANFAR release](https://doi.org/10.11570/23.0029). We used the catalog DM for coherent and interchannel dedispersion, and the archive example's cable and QU-fit sign convention. We normalized each channel using outer-quarter intensity fluctuations, retained only the common time interval, and subtracted a blank mean in each parity set. [Processing details](reduction.md) and [archive hashes](sources.json) accompany the [reduced I and Q+iU profiles](profiles.npz). These are derived band sums without absolute flux or electric-field phase.

On eight channels per event the reconstructed feed powers at the header DM correlated above 0.999 with the supplied powers. The catalog DM differs from that value. At catalog DM the minimum correlation was 0.455 over all 24 channels and 0.697 on the validation burst. No refit was performed. The estimated maximum dispersive delay from channel center to edge reached 6.11 ms, greater than the 5 ms trim in two events. Every on-window starts and ends at least 11.7 ms from the nearest limit of real aligned data. The blank touches the trimmed edge and may retain some sensitivity to FFT boundaries.

Run `python -B verify.py` offline to check the masks, angle and sign calculations and repeat all searches. Use `python -B retrieve.py --fetch` for the three recordings (6,445,155,550 bytes) and catalog. Then `python -B verify.py --raw` checks the original files and repeats the reduction with h5py, Requests and SciPy. The [partial runner](partial.py) first tries the original all-channel rule. It handles only the exact documented failure. Use `python -B figure.py` to redraw the figure.
