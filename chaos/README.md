# When would a chaotic transmission leave a visible trace?

**No candidate survived validation.** A repeat at 9.09 ms appeared in several radio fields. It ranked more highly in comparison directions. Optical data let us test whether an unknown clock and a brightness rule would recur together. Neither recurred as required. Simulated signals added to those observations show which kinds of link we could have seen.

| Test | Sample | Sufficient coverage | Repeated as predicted |
|---|---:|---:|---:|
| [Changing pairs of radio envelopes](findings.md) | 6 stars | 2 | 0 |
| [Same radio test on a new sample](extension/README.md) | 14 multiplanet systems | 6 | 0 |
| [Radio pairs with unknown duration](blind_radio/README.md) | 8 of those 20 stars | 8 | 0 |
| [Pulse intervals](intervals/README.md) | The same 20 stars | 18 with a long enough target sequence | No forecast qualified |
| [Two possible updates of optical brightness](optical/findings.md) | 248 stars | 178 | 0 |
| [Learn the optical period and the update rule](optical_blind/findings.md) | 93 of those stars | 70 | 0 |

The samples overlap. The original 168 Green Bank scans contributed 240.52 seconds on target. Disjoint portions of those same files added 34.36 seconds for [GJ 180](#a-check-on-gj-180) and 68.72 seconds for the eight-star search, bringing the total to **343.60 seconds on target** plus equal comparison time before masking. TESS provides repeated sectors of two-minute photometry. These data store intensity. They cannot recover the sign of a radio waveform or the optical field phase. Coverage means enough measurements to run a specified check.

## What can a receiver learn without a template?

The useful distinction is between finding a clock, predicting a signal and recognizing a code. We tested the first two in the archive. The coding experiment in the companion mathematical study uses synthetic data only.

- **A clock can be common to several directions.** With 799 durations and 63 frequency tiles per field, [the radio search](blind_radio/README.md) selected one prediction per star. At 1,545.59 MHz, the 9.09 ms feature ranked in the top percentile in 16 of 24 comparison visits and 6 of 24 target visits on fresh samples. Shared interference is plausible. At unit rms the same search recovered 55 of 64 simulated chaotic pairs and 54 of 64 pairs made from copied noise.
- **A learned rule has to transfer.** The [optical search](optical_blind/findings.md) measured the period separately in each sector between 5 and 24 minutes. We fixed a nonlinear predictor on the first sector. Even the closest observed period estimates differed by 1.43%, outside the 0.5% tolerance. With added signals from two unfamiliar maps, recovery was 16/48 at 0.3% peak brightness and 31/48 at 1%. Periodic and shuffled controls passed the clock test 67/72 times and the combined test zero times.
- **A timing rule needs resolved peaks.** In [the pulse search](intervals/README.md), 266 target and 331 comparison window–tile combinations had enough peaks to test consecutive intervals. None fit the two predicted branches. At six times the background rms the receiver recovered 198 of 236 covered simulations, or 198 of all 280 attempted. At 4.5 times the rms it recovered none. HIP 62207 and HIP 78459 each recovered all ten six-rms trials.

The mathematical companion in `Griboedow/chaos-attractor-lab` gives the assumptions for learning a period through fixed propagation delays, identifying a blurred skew tent, and testing parity separately from predictability (`docs/blind-clock/manuscript.md`). It also shows how two receivers can synchronize with each other while tracking the wrong trajectory (`docs/frontier-clock-sync.md`). For unknown propagation speed or clock scaling only the received period is directly observable. The radio tests above require the chosen delay to persist. The optical test allows a small change between visits.

## What might an engineer choose?

These are conditional engineering scenarios. There is no evidence for a particular transmitter or receiver at any of the stars.

| Situation | Possible design and cost | What an observer could test |
|---|---|---|
| The receiver lacks a replica of the waveform. The path changes slowly over one symbol. | In [differential chaos shift keying](https://arxiv.org/abs/1303.3177), send a new reference followed by a signed copy. This spends time and energy on the reference. The receiver needs timing and a channel stable enough for the copy to match. | Seek changing pairs AA BB CC. In detected power, the sign is lost. A varying envelope must survive integration. We tried four delays from 2.80 to 22.37 ms. |
| A receiver knows a nonlinear update rule and can measure relative brightness accurately. | Let each bit choose between two maps with the same steady amplitude distribution. A stable clock and a bright enough variable component are essential. Natural variability competes with the modulation. | Look for a common relation between successive absolute brightness levels across visits. The [TESS experiment](optical/findings.md) tested a slow version at 2, 8 and 16 minutes per symbol. |
| Amplitude fades, but individual pulses are still detectable and accurately timed. | [Chaotic pulse-position modulation](https://doi.org/10.1103/PhysRevLett.89.277905) encodes bits as small changes in pulse timing. Losing a pulse merges two intervals. Timing jitter must be much smaller than the shift. | TESS cannot resolve microsecond intervals. We tested a [slower radio analogue](intervals/README.md) with spacings of 5.59–44.74 ms. |
| A dedicated, relatively bright link supports a matched receiver. | [Synchronized chaotic oscillators](https://doi.org/10.1103/PhysRevLett.64.821) can track a transmitted drive. Parameter mismatch, propagation distortion and low signal level make acquisition difficult. [Fibre experiments](https://doi.org/10.1038/nature04275) establish feasibility in a controlled medium. | Retain a waveform with the relevant bandwidth and test synchronization on unseen samples against ordinary signals. We have no such measurement here. |

The repeating reference is a plausible acquisition aid for an unfamiliar waveform. A [delayed copy](https://arxiv.org/abs/1211.6470) works with ordinary noise as well. If the limiting resource is energy per delivered bit, we have no reason from this experiment to favor a chaotic generator. A [known spreading sequence](https://arxiv.org/abs/1111.0547) also gives the receiver a way to reject interference. For in-system traffic the intended receiver may lie near a second planet and the beam may never reach us. Multiple planets by themselves say nothing about transmitters or geometry.

## Where the archive was useful

- **Radio.** The strongest observing conditions at half the local rms in the pilot were toward HIP 62207, with 29 of 32 trial coordinates recovered, compared with 7 of 32 toward HIP 118212. At one local rms the two radio samples together recovered **237 of 256 eligible injections** and **237 of 640 attempted**. The stricter original mask failed the pilot coverage requirement. We [documented the quantization adjustment](quantization.md) before the validation scores. The extension used that adjustment unchanged.
- **Propagation.** The six pilot distances are 6.55–26.73 pc. [Splitting the band into 5.86 MHz pieces](geometry/README.md) increases the dispersion measure allowed for one sample of delay from 0.69 to 18.36–26.69 pc cm⁻³. These are calculated tolerances. The electron columns and scattering along the actual paths remain unknown.
- **Optical.** At an unknown starting phase, 8-minute steps of 0.2% peak brightness were recovered in 10 of 24 star pairs, including TIC 207492082 and TIC 88228576. No 0.05% trial passed. With 16-minute steps, three trials repeated at the wrong duration in both sectors. The data favor a few exposures per symbol in this particular search.

![Recovery of pairs and the tent law after varying signal strength, generator and sample alignment](recovery.png)

The [calibration above](findings.md#can-we-tell-copied-chaos-from-copied-noise) uses **simulations on recorded backgrounds** from two pilot fields. At unit rms the repeat detector recovered 59 of 64 tent-map signals and 59 of 64 copied-noise controls. Adding a check for the specific forward map retained 59 and zero respectively. Integrating across a boundary only 175 µs away left 47 detectable repeats and no successful map identifications. A receiver could therefore recognize the framing of a link while missing the very feature used to generate it.

## Can we recover the shape after averaging?

For the same 64 half-sample injections where the original shape test failed, [a receiver using third moments](half_sample/README.md) retained **46 of 47** correctly located pairs. On six other stars it recovered 136 of 192 placements. Asymmetric random pulses also fooled that receiver. Its replacement learned to reject short pulses and lost sensitivity when the amplitude doubled.

[Normalizing by the power shared by both copies](moments/README.md) retained all 160 correctly located pairs in 192 double-strength trials. At unit rms a stochastic process with one step of memory passed both tests in 62 of 192 placements. These are calibrations on measured backgrounds. The test can detect a direction of time shared by different processes.

An [exact stochastic counterexample](moment_match/README.md) matches all four population measurements. In a separate experiment the receiver made the same decision for the tent and the stochastic signal in 173 of 192 paired trials at unit rms and in all 192 at double strength. Both were given the same repeated framing. Even perfect estimation of these four numbers cannot tell the generators apart.

A [fifth measurement](skewness/README.md) estimates the skewness shared by the two copies. Its threshold came from the two ideal distributions. In fresh unit-rms simulations it kept all 128 tent passes and reduced the matching random process from 127 passes to eight. All 54 passes from a different random process survived. A detector can reject a specific explanation while remaining sensitive to others.

## A check on GJ 180

The original [multiplanet test](extension/README.md) failed on this star. Its positive target score prompted a further check at **1,484.07 MHz and 11.185 ms**, fixed in the [follow-up plan](gj180_plan.md). We took 16 previously unused windows from each of the same six files, in groups of four. They share the original date and instrument.

| Added signal at the fixed settings | Target above control | Positive target and above control | Counts in the three target scans |
|---|---:|---:|---|
| None | 9/12 | 2/12 | 1, 1, 0 |
| Half the local rms | 11/12 | 11/12 | 3, 4, 4 |
| One local rms | 12/12 | 12/12 | 4, 4, 4 |

A control score can be very negative. Beating it does not establish a positive match. The [extra samples](gj180_manifest.csv) failed the requirement of nine positive wins, including at least two in each visit. The [injections](gj180.csv) demonstrate sensitivity at known settings. These are repeated measurements within the original scans, not twelve independent observations.

## Replay and limits

The [pilot](findings.md#reproduce), [multiplanet](extension/README.md#reproduce), [dispersion](geometry/README.md#reproduce-the-calculation) and [optical](optical/findings.md#reproduce) reports link the source observations, scripts and tests. Run `python gj180.py` here to fetch and score the disjoint follow-up windows. Run `python verify.py` to check the published totals offline. Detailed protocols precede the respective measurements locally. The repository provides no externally timestamped registration.

The trials reuse real backgrounds and fixed choices. A recovered artificial signal gives a conditional sensitivity check. The results set no prevalence or transmitter-power bound. Narrower signals, other clocks and maps, intermittent traffic and phase-only modulation are largely unconstrained. A positive result would still need localization, ordinary-source controls and independent new observations.
