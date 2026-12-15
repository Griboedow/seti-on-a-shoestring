# A response keyed to four pulsar rotations

**None of the 191 pulsars passed the individual screen.** The strongest result was J1543−0620, with a one-sided shift rank of 0.00206, rising to 0.394 after accounting for the 191 sources. The combined score was 1.445 (p = 0.07416), below the evidence required by our 0.0125 threshold. Moving the response one rotation earlier gave −0.637 (p = 0.73546).

Take four successive pulse energies. If the first pair and the second pair change in the same direction, use +1. If they change in opposite directions, use −1. A hypothetical transmitter could use this sign to choose between two quiet intervals after the fourth pulse and invert that choice to send the other bit. It would keep a bit for eight groups of four rotations. We ask whether odd and even groups independently recover the same bit.

## What was measured

The [sampling frame](../data/) excludes both pilot pulsars. We used the frequency-averaged Stokes I profiles from [Keith's MeerKAT archive](https://doi.org/10.5281/zenodo.18980772) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Gate boundaries](gates.csv) come from the published masks. The derived [offline input](windows.npz) contains four mean intensities per rotation in order of main pulse, pre-pulse reference, early interval and late interval. We subtracted the reference from the main pulse and compared the two quiet intervals.

Of 192 pulsars, J1112−6103 lacked a suitable pair of quiet intervals. The other 191 provided 203,395 rotations. Seven required a shift of the interval pair to stay within the archive mask. After trimming the tails, 198,144 rotations remained. Allowing equal margins for all possible frame offsets left 179,808 rotations at the selected offsets. The 86,848 held-out rotations supplied 2,714 blocks. Odd and even signs agreed in 1,350 of them (49.74%).

We [fixed the rule](protocol.md) before scoring the new sources. The first half chose one of 32 frame offsets. Each of two later sections compared the vectors of odd and even block estimates by their cosine similarity. We evaluated the unshifted mean against all pairs of circular displacements of the response, one per section. The [source table](scores.csv) gives these upper-tail fractions, the Bonferroni correction across eligible pulsars and the one-rotation-early control. Sign agreement counts are descriptive. The population test gives each source equal weight after centering and scaling by its own shifts. It uses 49,999 simulated populations under the shift model and a plus-one upper-tail rank.

## How small a response could pass?

The individual test rarely recovered a weak response after multiple testing. At 0.5 noise scales the pulse-linked injections passed 7 of 1,528 times. At 1.0 they passed 357 of 1,528 times. Neither group of unrelated-key controls produced an individual pass.

The combined test had greater sensitivity to a widespread response. With a 0.5-scale response in 10 of 191 pulsars, it recovered 149 of 2,000 simulated populations. With the same response in 38 pulsars, that rose to 1,543 of 2,000. The corresponding unrelated controls crossed the threshold 23 and 40 times. The control rate in the latter setting (2%) exceeded the nominal 1.25%, a reason to treat these simulations as conditional benchmarks.

![Recovery of planted responses and unrelated controls under different prevalence assumptions](sensitivity.png)

The [supplementary plan](population-plan.md) fixes the background, source sampling and detection threshold. The [summary](summary.json) gives all counts. A trial perturbs the measured intensity difference on the fourth rotation before clipping, in units of its training noise scale (1.4826 times the median absolute deviation). It uses the receiver's measured key. An unrelated key at the same amplitude is the control. The simulated populations resample [eight trials per source](injections.csv) on the same recorded backgrounds.

The rank tests assume approximate shift invariance, independent validation sections and independent pulsar recordings. Scattering, pulse variability, interference and gain changes can break those assumptions. The two gates constrain delay and geometry. A separate observer might measure a different key. These checks do not model that loss or establish a sky-wide prevalence limit.

## Reproduce

From this directory, run `python verify.py` with NumPy for offline checks. The verifier rebuilds gate positions from the archive catalog, recomputes offsets and enumerates every shift pair directly for each observed source, then replays the sensitivity trials and population draws in a temporary directory. To regenerate from source data, follow the [acquisition steps](../data/README.md), run `python extract.py PATH_TO_CACHE`, then `python response.py` and `python figure.py`. The latter uses Matplotlib.
