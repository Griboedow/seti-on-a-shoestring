# When would a chaotic transmission leave a visible trace?

**No signal passed the repeat tests.** We found real observations in which the receiver could recover simulated signals and others in which even a strong injection failed. The most useful distinction was between detecting a repeat and recognizing the dynamics inside it.

| Test | Sample | Sufficient coverage | Repeated as predicted |
|---|---:|---:|---:|
| [Changing pairs of radio envelopes](findings.md) | 6 stars | 2 | 0 |
| [Same radio test on a new sample](extension/README.md) | 14 multiplanet systems | 6 | 0 |
| [Two possible updates of optical brightness](optical/findings.md) | 248 stars | 178 | 0 |

The radio sample contains 168 distinct Green Bank scans, with 2.863 seconds sampled per scan, about four minutes on target plus equal control time. Additional [GJ 180 windows](#a-check-on-gj-180) cover 34.36 seconds on target. TESS provides repeated sectors of two-minute photometry. These archives store intensity. Neither can recover the sign of a radio waveform or the optical field phase. Coverage here means enough measurements to run the specified check. It does not imply a detectable link.

## What might an engineer choose?

These are conditional engineering scenarios. There is no evidence for a particular transmitter or receiver at any of the stars.

| Situation | Possible design and cost | What an observer could test |
|---|---|---|
| The receiver lacks a replica of the waveform. The path changes slowly over one symbol. | In [differential chaos shift keying](https://arxiv.org/abs/1303.3177), send a new reference followed by a signed copy. This spends time and energy on the reference. The receiver needs timing and a channel stable enough for the copy to match. | Seek changing pairs AA BB CC. In detected power, the sign is lost. A varying envelope must survive integration. We tried four delays from 2.80 to 22.37 ms. |
| A receiver knows a nonlinear update rule and can measure relative brightness accurately. | Let each bit choose between two maps with the same steady amplitude distribution. A stable clock and a bright enough variable component are essential. Natural variability competes with the modulation. | Look for a common relation between successive absolute brightness levels across visits. The [TESS experiment](optical/findings.md) tested a slow version at 2, 8 and 16 minutes per symbol. |
| Amplitude fades, but individual optical pulses are still detectable and accurately timed. | [Chaotic pulse-position modulation](https://doi.org/10.1103/PhysRevLett.89.277905) encodes bits as small changes in pulse timing. Losing a pulse merges two intervals. Timing jitter must be much smaller than the shift. | Test whether successive intervals follow two displaced branches. This requires pulse timestamps. These TESS exposures cannot resolve the demonstrated microsecond intervals. |
| A dedicated, relatively bright link supports a matched receiver. | [Synchronized chaotic oscillators](https://doi.org/10.1103/PhysRevLett.64.821) can track a transmitted drive. Parameter mismatch, propagation distortion and low signal level make acquisition difficult. [Fibre experiments](https://doi.org/10.1038/nature04275) establish feasibility in a controlled medium. | Retain a waveform with the relevant bandwidth and test synchronization on unseen samples against ordinary signals. We have no such measurement here. |

The repeating reference is a plausible acquisition aid for an unfamiliar waveform. A [delayed copy](https://arxiv.org/abs/1211.6470) works with ordinary noise as well. If the limiting resource is energy per delivered bit, we have no reason from this experiment to favor a chaotic generator. A [known spreading sequence](https://arxiv.org/abs/1111.0547) also gives the receiver a way to reject interference. For in-system traffic the intended receiver may lie near a second planet and the beam may never reach us. Multiple planets by themselves say nothing about transmitters or geometry.

## Where the archive was useful

- **Radio.** The strongest observing conditions at half the local rms in the pilot were toward HIP 62207, with 29 of 32 trial coordinates recovered, compared with 7 of 32 toward HIP 118212. At one local rms the two radio samples together recovered **237 of 256 eligible injections** and **237 of 640 attempted**. The stricter original mask failed the pilot coverage requirement. We [documented the quantization adjustment](quantization.md) before the validation scores. The extension used that adjustment unchanged.
- **Propagation.** The six pilot distances are 6.55–26.73 pc. [Splitting the band into 5.86 MHz pieces](geometry/README.md) increases the dispersion measure allowed for one sample of delay from 0.69 to 18.36–26.69 pc cm⁻³. These are calculated tolerances. The electron columns and scattering along the actual paths remain unknown.
- **Optical.** At an unknown starting phase, 8-minute steps of 0.2% peak brightness were recovered in 10 of 24 star pairs, including TIC 207492082 and TIC 88228576. No 0.05% trial passed. With 16-minute steps, three trials repeated at the wrong duration in both sectors. The data favor a few exposures per symbol in this particular search.

![Recovery of pairs and the tent law after varying signal strength, generator and sample alignment](recovery.png)

The [calibration above](findings.md#can-we-tell-copied-chaos-from-copied-noise) uses **simulations on recorded backgrounds** from two pilot fields. At unit rms the repeat detector recovered 59 of 64 tent-map signals and 59 of 64 copied-noise controls. Adding a check for the specific forward map retained 59 and zero respectively. Integrating across a boundary only 175 µs away left 47 detectable repeats and no successful map identifications. A receiver could therefore recognize the framing of a link while missing the very feature used to generate it.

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
