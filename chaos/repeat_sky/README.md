# A polarization delay that survived three bursts

**The first search passed at 336 µs in all three bursts of FRB 20220912A. A repeating 21-slot pattern failed in all three.** In two bursts every tested lag gave appreciable correlation. Smooth random rotations with no clock reproduced the apparent success of the original search in 24/24 trials.

![The broad correlation of polarization signs in all three recorded bursts compared with sharp peaks at multiples of 21 samples after adding a repeating test sequence](repeat.png)

A [demonstrated laser link](../repeat_link/README.md) left a period in some error-prone measurements. We used the same positive-lag test on two simultaneous measurements per source, from previously examined observations. We searched for a repeat interval on the first stretch and required the same lag in subsequent stretches. The [protocol](protocol.md) gives the physical observables, limits and vetoes. A repeating word could be a synchronization aid on an irregular carrier. Repetition alone cannot identify its origin.

## Four classes, five targets

The last two columns count exact recoveries of a simulated 50-slot word in **all** stretches, including the first lag search. We used twelve trials per setting and all measured backgrounds. The applied changes are to measured quantities with no new noise realization.

| Target and phase measurement | Samples per stretch | Best lag in each stretch | First lag passed throughout? | Weaker change | Stronger change |
|---|---|---|---|---:|---:|
| [J0953+0755](J0953_sky.csv), radio pulse longitude | 1,300 each | 30, 64, 101 spins | No | ±256 µs, 0/12 | ±1,024 µs, 0/12 |
| [W3 OH](W3_sky.csv), curvature of relative feed phase | 228, 252, 252 | 127, 60, 60 integrations | No | ±15°, 12/12 | ±45°, 12/12 |
| [FRB 20220912A](NRT_sky.csv), linear polarization angle | 1,875 each | 21, 49, 16 samples | Yes | ±15°, 12/12 | ±45°, 12/12 |
| [Her X-1](Her_X-1_sky.csv), first spin harmonic | 153, 144, 159 | 78, 18, 48 spins | No | ±10°, 0/12 | ±30°, 12/12 |
| [Cen X-3](Cen_X-3_sky.csv), first spin harmonic | 136, 120, 118, 118 | 52, 24, 27, 40 spins | No | ±10°, 6/12 | ±30°, 12/12 |

No set of twelve nonrepeating fair-sign replays passed in any target. The [pulsar replays](J0953_trials.csv) chose lag 100 in ten of twelve stronger trials. The initial result provides no useful exclusion there. The second and third W3 stretches both preferred lag 60 after the first chose 127. That later coincidence cannot validate a choice made in the first stretch. The bursts use 16 µs Stokes samples. Their polarization direction leaves the electromagnetic carrier phase unmeasured.

## Why the first test passed

At lag 21 the smaller of the two measured sign correlations was 0.671, 0.107 and 0.256. Each exceeded all 999 eight-sample block permutations, including the search over all lags in the first burst. The off-burst checks stayed clear. Yet **113, 61 and 113 of the 113 tested delays** reached the 0.1 correlation cut in both sets. The permutation breaks correlations extending over more than eight samples. The blank sky lacks the polarized burst whose slow variation creates this problem.

We then [specified two checks](followup.md) using the same measurements. A short repeated pattern should produce sharper peaks at multiples of 21 and allow the first 44 cycles to predict the next 44 across frequency sets. Neither succeeded. The [mean peak excess](folded.csv) over neighbors was below 0.01 in absolute value in all six tracks. In the weaker direction the first-to-second half correlations were −0.284, +0.191 and −0.311. There was no search for a new phase alignment.

| Counterfactual added to the measured bursts | First test, any accepted lag | First test at exactly 21 | Both follow-up checks at 21 |
|---|---:|---:|---:|
| Repeated word, ±3° | 24/24 | 22/24 | 20/24 |
| Repeated word, ±15° | 24/24 | 24/24 | 24/24 |
| Independent signs, ±15° | 0/24 | 0/24 | 0/24 |
| Smooth random changes, 15° rms | 24/24 | 0/24 | 0/24 |

The [smooth comparison](counterexamples.csv) shows a failure of specificity in lag selection. It did not predict the number 21. These diagnostics favor broad correlation over a 336 µs clock. They leave room for other waveforms, drifting clocks, intermittent or much weaker modulation. The added signal rotates each whole sample including noise. The [fraction of emission under control](../source_phase/README.md) matters for interpreting sensitivity.

On the radio pulsar, a [follow-up using the full longitude and all multiples](../longitude_clock/README.md) resolved the 50 versus 100 ambiguity in all twelve strong coordinate replays. The measured sky failed that test too.

## Reproduction

Run `python verify.py` for the measured scans, two independent implementations of lag correlations, all controls and summary checks. Use `python verify.py --all` to repeat 180 original and 96 follow-up simulations. After [restoring the calibrated burst archive](../source_phase/README.md), add `--raw` to rebuild the polarization sums in memory and compare them to [the saved reduction](linear.npz). Run `python figure.py` to redraw the comparison. The [plan](plan.json), [initial results](results_lock.json), [later protocol](followup_plan.json) and [audit](fold_lock.json) have local hash records, without an external timestamp.

The [Parkes](../parkes_count/README.md), [Green Bank](../maser_phase_control/README.md) and [NICER](../spin_harmonics/README.md) inputs retain the original citations and limitations. Derived polarization sums use D. M. Hewitt et al., [Dense forests of microshots in bursts from FRB 20220912A, data release](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We removed blank-window means, normalized and split the frequency channels, summed Stokes parameters, and calculated signs and their temporal correlations.
