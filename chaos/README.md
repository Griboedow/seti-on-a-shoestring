# When would a chaotic transmission leave a visible trace?

**No candidate survived the follow-up checks.** A reason to use chaos would be a weak control input on an already powered oscillator. Expansion can amplify a tiny command before accumulated uncertainty makes it unreadable. We tested this idea on [measured radio phase residuals](phase_window/README.md), searched [bright radio peaks](return_radio/README.md) for controlled transitions and looked for [hidden order in 320 stars](return_optical/README.md). Three promising short-term forecasting patterns proved sensitive to ordinary stellar cycles.

## What physical conditions would make the design useful?

[Compare possible constraints](conditions.md) with the measurements required to distinguish them from ordinary source and instrument effects.

| Requirement | Observable check and limitation |
|---|---|
| An existing source with substantial output, a small actuator and predictable expansion | [A laboratory laser](return_optical/README.md#does-the-receiver-respond-to-a-real-chaotic-source) showed a transferable nonlinear forecast that lost skill at longer delays. None of the stars repeated the full criterion. Passive observations cannot establish control authority. |
| A measured response that beats simple delayed observation | In a [driven transistor oscillator](laser_control/README.md) waiting 130 ms raised input-sign accuracy from 46–47% to 66% at 15 Hz. The periodic circuit gave 67%. The continuing drive confounds an isolated-impulse interpretation. |
| A response that persists after a short command | An [excitable laser](controlled_response/README.md) fired 250 ps after 366/500 strong inputs and 0/500 weak ones. Reading two closer levels directly at the input worked better. |
| Information after a digital input ends | A [pumped fiber laser](pump_memory/README.md) distinguished the two runs with 97.7% mean accuracy just after the pulse at 43 kHz. A linear readout gave 98.9%, and the pre-pulse reference already gave 93.7%. |
| An irregular carrier and a locally driven reference | In a [published chaotic laser link](qcl_bits/README.md) subtracting analog signals gave 12 errors in 191 bits. Every fixed rule using both published local bits made at least 75. [Minimizing the residual](qcl_light/README.md) was a poor way to choose the reference gain. |
| A local reference at each end of a shared line | In a [two-way circuit experiment](duplex/README.md) 41 later transitions followed a clock fitted to the analog readouts. [Opposite errors](duplex_balance/README.md) canceled less than expected. |
| A short change of coupling followed by a return to the same setting | In [six coupled circuits](circuit_memory/README.md) phase alignment revealed sweep history on a later pass. One sinusoid per channel retained most of the effect. |
| A weak phase kick and a missing measurement | A [negative multiplier](kick_reference/README.md) removes one reading from the phase decision. On [three burst backgrounds](missing_phase/README.md), it gave 85–96% joint accuracy for simulated signs. A twice-stronger passive kick tied it. |
| A powered oscillator with adjustable gain and loss | [Full oscillator equations](pump_kick/README.md) initially lost to passive rotation. [Retuning](pump_window/README.md) raised simulated sign accuracy to 98.27% at eight times the cycle length. [Hardware plots](phase_winding/README.md) show a different phase law. |
| A small actuator on a source that is already running | The [direct switch](pump_budget/README.md) used under 0.01% of positive work in two models. [Two maser receivers](maser_gap/README.md) agreed on 173/192 simulated signs at ±0.352°, yet a blind detector missed all 64 insertions at that scale. |
| An unstable drive with a separate phase monitor | Measuring the [simulated pump](pump_reference/README.md) raised sign recovery from 49.8% to 91.6%. [X-ray pulsars](harmonic_pump/README.md) lacked precision. On [CY Aqr](optical_pump/README.md) a simple timing shift reproduced the effect. A [laboratory transducer](beam_reference/README.md) saw a strong harmonic absent from the command. |
| Too little time to estimate an ordinary clock | With a [stable clock](plateau_link/README.md) passive steps overtake an upper bound for the specified doubler. A [finite window](plateau_bound/README.md) tightens the bound. On a [spacecraft link](plateau_radio/README.md) a long fit initially failed. [One frequency derivative](plateau_curve/README.md) restored 99.9% joint accuracy for synthetic steps on two new intervals. |
| A receiver confined to one direction | A [switching radio reflector](spatial_phase/README.md) preserved 97–100% of bits on axis. [Ordinary switching schedules](spatial_control/README.md) reproduced the modeled angular contrast. [Two Earth sites](site_geometry/README.md) subtend very small angles at our radio sources. |
| Discrete phase steps on a free-running oscillator | A [doubling rule](sector_reference/README.md) exposed sector boundaries in uniformly scattered phases. A clocked table did the same. No grid repeated in [pulsar voltages](sector_pulsar/README.md), [three other classes](sector_sky/README.md) or [CHIME bursts](chime_grid/README.md). |
| A slowly turning reference | [Feed powers](swing_track/README.md) preserved a known 130° swing. A [local forecast](sector_track/README.md) recovered simulated sectors through a turn. A [six-cell periodic waveform](sector_table/README.md) passed only in the forward direction. |
| A repeatable position-angle swing across pulses | A [longitude template on Vela](pulsar_swing/README.md) recovered 24/24 whole-vector replays. [Subtracting steady polarization](pulsar_dilution/README.md) also exposed a simulated change of 40% of a modeled component. Neither test passed on unmodified data. |
| A known starting state and a readout before uncertainty dominates | A [complex voltage recording](return_phase/README.md) in the Voyager 1 direction preserved short-term phase. All 64 synthetic signs were read correctly, with unchanged instantaneous power. The signal was an engineering control. |
| Enough gain before the useful forecast expires | [A synthetic input of ±0.352°](phase_window/README.md) grew to ±90° in eight phase doublings. All 120 overlapping phase pairs supported both signs at that delay. At twelve steps uncertainty erased the guarantee. The same linear gain worked equally well. |
| A persistent choice of paths discernible despite calibration changes | [76 balanced sets](return_optical/README.md#two-forecasts) of four-point orderings hide a restriction from every three-point projection. No set repeated under the test conditions. Ordinary periodic sources can have the same four-point statistics. |

These are separate checks. No target has demonstrated all these properties. The mathematical companion in `Griboedow/chaos-attractor-lab` derives the command and uncertainty bounds in `docs/frontier-control-channel.md` and constructs the balanced sets in `docs/frontier-order-words.md`.

## Four classes of variable sources

The strongest evidence for different parts of a possible channel occurs in different objects. A pulse clock can tell a receiver when to sample. A brief memory of field phase can give it a reference. A reproducible rule would still have to restrict the next state beyond what noise, a narrow spectrum or an ordinary orbit explains.

| Source class | What the observations resolve | What failed to repeat |
|---|---|---|
| Pulsars | [1,257 rotations of B0329+54](pulsar_order/README.md) resolved the pulse in two frequency bands. [B1642−03 voltages](pulsar_field/README.md) showed excess power in 78 of 96 corrected gates. | No shared four-pulse rule in B0329+54. B2111+46 lacked contrast. Neither a fixed field increment nor an [expanding phase map](pulsar_map/README.md) predicted two fresh blocks in B1642−03. |
| OH masers | [Four of twelve line windows](masers/README.md) in three fields had adequate contrast. At 1665 MHz, S269 showed stronger field correlation at 87 µs than the [offset pointing](masers/fields/README.md). | No phase-increment rule transferred. A [sign-changing echo](signed_echo/README.md) at 1667 MHz failed both fresh W3(OH) samples. [Path motion and illumination](signed_echo/limits.md) limit this receiver. |
| Repeating fast radio bursts | [FRB 121102](repeat_frb/README.md) supplied 1,280 eligible FAST events and five Green Bank bursts with complex voltages. | The early fluence rule and clock failed in 597 later events. A coherent copy at 163.84 µs failed in four further bursts. |
| Accreting binaries | [18 X-ray systems](accretion/README.md) supplied intensity modulation phase in three bands. Vela X-1 retained its known 8.965-day orbital cycle and relative phase. | No phase-dependent brightness rule transferred across the three epochs. Electric-field phase is unavailable in these data. |

A [repeat search on all four classes](repeat_sky/README.md) found a 336 µs delay in three bursts of FRB 20220912A. The first 44 cycles never predicted the next 44 across frequency sets. Smooth random rotations also triggered the original search. The classes have different sensitivity limits and cannot be combined into a population bound. The radio exposure totals below refer to the stellar intensity surveys.

Two later W3(OH) stretches preferred the same 2.684 s delay. [Nine new stretches](oh_sixty/README.md) failed to reproduce either the delay or its phase pattern.

[Bright polarized samples](bright_grid/README.md) made an injected four-sector reference detectable across all three Nançay bursts. No order passed on the actual sky. The smallest measured margin was 0.014 above threshold, shared across all 24 replays.

[B0329+54 voltages](slope_pulsar/README.md) supplied a pulse clock for all 384 subsequent rotations. Fitting a constant phase rate recovered many moving simulated references. No sky frequency qualified. In [GX 339−4](sky_memory/README.md) the earlier side of an outburst had a harder spectrum at similar brightness. A linear model of recent brightness identified the branch at least as well as a spectral threshold.

## Does a natural amplifier or polarization supply a second measurement?

| Observable | What the receiver can use | Outcome |
|---|---|---|
| [B1641−45 and a foreground OH cloud](stimulated_oh/README.md) | The published 1720 MHz profile has about 5% extra pulsed power. Seven later Parkes date estimates were positive. | Neither confirmation pool cleared its threshold. An aligned ±10% change in the illuminating pulse was too small to recognize from the added line alone. |
| [Interstellar scattering in two pulsars](scintillation/README.md) | A 119 µs interference fringe in B0834+06 predicted the next window's mean phase to within 0.5°. | It weakened in the last interval. None of six phase forecasts transferred twice. |
| [Giant pulses of B1937+21](parallel_reference/README.md) | Complex voltages matched 72/94 pulse pairs. On [4,608 additional events](reference_age/README.md), updating the calibration raised expected signs from 44.9% to 83.1% after 30 s. | Three quarters of the events were assigned to calibration. The two-band sign rule failed. Natural scattering explains the phase relation. |
| [One flash at two observatories](two_sites/README.md) | A bright FRB peak provided a timing reference. Receiver noise verified the frequency order in two Nançay products. | Only 125/233 curvature signs agreed away from the peak. With 67 versus two accepted slots, independent selection was the larger obstacle. |
| [Parkes and FAST pulse counts](paired_pulses/README.md) | A stored 128-pulse reference located all 20 intact frames. Peak positions found 1,273/1,280 starts when one pulse was removed in the middle half. | Losses in the first or last eight positions gave 16/320. Ordinary median bits matched intact frames equally well. The original data were already paired. |
| [Changing only pulse order](permutation/README.md) | Seven simulated bits fit in eight pulses without changing any brightness value. Both rules and their clocks were recognized in 32/32 placements each. | Neither rule repeated on the sky. Digital ordering recovered 95–96% of words, the tent map 90–91%. |
| [Parkes powers and spin phase](parkes_count/README.md) | The public powers recovered the pulse order across both files. A separate local baseline removed most of a displaced-window correlation. | The original background check failed. Even the widest simulated phase steps recovered only 9% of complete seven-bit words. |
| [Fewer clean pilots](pilot_budget/README.md) | With 12 rather than 24 pilots per 32 events, the number of usable sign decisions rose from 278 to 734 on the later records. | Accuracy fell from 75.2% to 67.7%. A [pilot-free comparison](differential_tail/README.md) reached only 57.0% on 1,094 transitions. |
| [Eight bands on the same pulses](band_diversity/README.md) | At twelve pilots, sign recovery rose from 480/740 to 608/740. | Both dates failed the sign rule. A common shift of prompt and tail cancels. [Path separation](path_geometry/README.md) could span several AU. |
| [Two circular polarizations](hand_reference/README.md) | With unknown phase origins, [seven bits per angle](phase_rounding/README.md) and full magnitudes preserved 191/196 decisions on new pulses. | The search for opposite rotations missed even full simulated switches. |
| [Magnitude of the phase](phase_magnitude/README.md) | A map can have perfectly random signs and still predict the next sign from the current angle. | Even [six pulses per state](phase_repeats/README.md) failed to recover the injected two-step relation in measured data. |
| [Polarization of two W3 lines](line_polarization/README.md) | A [half-symbol correction](clock_phase/README.md) found all 128 strong simulated clocks, up from 51 on the same trials. | None of four fresh 2017 stretches confirmed switching. Even a receiver fault could reproduce the signal. |
| [Angle between the two lines](polarization_angle/README.md) | A simultaneous dot product rejects an arbitrary shared unitary rotation. Averaging eight vectors first recovered 64/64 strong simulated map clocks. | No transfer in six later files. A fault at one frequency exactly imitates the proposed one-line switch. |
| [Two flanks of one OH feature](maser_phase_control/README.md) | Subtracting the interpolated phase canceled a common offset and delay. The receiver recovered the clock and rule in 64/64 strong simulations. | Only 30/62 and 29/63 signs agreed in the two later stretches. With half the polarized component rotated, no injected rule passed. |
| [FRB 121102 polarization](polarization_clock/README.md) | Four strong windows retained 88–99.5% integrated linear polarization after correcting for Faraday rotation. | No shared switching pattern. The selected long interval gave too few symbols. A simulated receiver rotation reproduced source switching. |
| [FRB 20220912A peak polarization](source_phase/README.md) | Relative angles were measurable on 139 peaks. Whole-peak rotations up to 3° recovered the simulated map in 57/64 placements. | No observed phase rule. Changing only the modeled narrow contribution failed in 64/64 trials even at 12°. |
| [Four-bit words with one lost reading](word_channel/README.md) | Setting a fifth parity sign at initialization improved recovery on both burst backgrounds without a fifth observation. | The initial tolerance halved. Neither comparison with conventional encoders met the required advantage on both bursts. |
| [Vela microstructure at 1 µs sampling](isolated_peaks/README.md) | In 128 rotations, 211 accepted peaks had median estimated excess fractions of 35–38%. | Interleaved angles differed by about 2.5°. Neither the phase rule nor the predicted advantage of the parity correction transferred. |
| [All 65,536 fifth-sign choices](word_bank/README.md) | Exactly 256 avoid a single-loss ambiguity. The parity rule is among 32 with the largest worst-case separation. | Choosing the best protected rule separately for each measured sample gained at most 0.55 percentage points over parity. |
| [Spin phase of Her X-1 and Cen X-3](xray_pulses/README.md) | At equal expected photon loss the known pulse peak improved simulated bit recovery in both accreting systems. | No four-spin rule repeated across 6,101 held-out spins. Refitting the gate recovered no 10% injections in 40 event-level trials. |
| [Two harmonics of the spin profile](spin_harmonics/README.md) | The second harmonic's magnitude distinguished rigid shifts from two delayed paths in 8/8 simulated trials per target at 45°. | The phases alone can be identical. Small shifts remained ambiguous. No phase rule repeated in the data. |

## What did a second path or an irregular clock buy?

| Situation | Measured opportunity | Main limitation |
|---|---|---|
| An unknown illumination field and a moving second path | [Three lines in earlier W3 voltages](maser_targets/README.md) qualified. In [simulations with tracking](drifting_echo/README.md), accepted 40% chaotic copies gave 5.3% sign errors versus 48.3% with a fixed axis. | No moving phase rule repeated in the 2016 lines. An ordinary random reference worked comparably well. |
| An irregular source whose pulse intervals should stay broadly similar | In [Kepler data](stellar_timing/README.md) a simulated 192 s timing grid increased the width of V445 Lyr intervals by 11%, versus factors of 9–10 in two quieter stars. | No grid recurred in 1,761 measured intervals. The irregular star was harder to read at small displacements. |
| An emitter that can delay a burst more easily than produce a new one | [Two repeating FRBs at four telescopes](burst_timing/README.md) supplied 1,107 validation pairs of waits. A reserved timing slot rejected the single-slot imitation in simulations. | No prediction transferred. With 20% simulated burst loss a timing signature survived while correct symbol coverage fell to 40–47%. |

## Can the receiver use irregular light without an exact replica?

| Design | What worked | Limitation |
|---|---|---|
| Learn the next intensity from clean pilots | On a [recorded chaotic laser](reference_prediction/README.md) a simulated shutter needed 7.3–7.7% attenuation for 10% bit error, versus 27% with linear prediction. | A known waveform needed only 2.5%. The nonlinear advantage did not repeat on five Kepler stars. |
| Keep a shutter open for half of every integration | Six alternating choices on a [recorded laser](sample_gate/README.md) gave 97–99% accuracy on simulated bits. Six equal choices gave 50%. | [Beta Pictoris](gate_stars/README.md) missed a repeat in later sections. The [MV Lyrae clock](mv_gate/README.md) changed phase across visits and only 2/24 strong injected clocks passed. |
| Recognize a change of bit across a word boundary | Including transitions between adjacent words recovered [24/24 simulated Kepler clocks](word_clock/README.md) on MV Lyrae. | Only 1/24 transferred through the same test on later TESS records. No observed clock repeated. The [ultraviolet experiment](uv_gate/README.md) also lacked a stable best exposure. |
| Resolve the two halves of each frame | [Shorter TESS integrations](resolved_gate/README.md) recovered 24/24 matched simulations. | [Barycentric timing](arrival_gate/README.md) recovered 36/36 simulated 2% signals but favored the correct clock in 24. No stable observed phase. |
| Wait until the next sample looks predictable | [241 TESS stars](state_slots/README.md) supported three comparisons. The local predictor gained a median 1.14% over using all times in later visits. | A linear predictor usually beat it on the same slots. Extra receiver noise of 5% of the calibration scatter halved slot agreement in simulations. |
| [Limit each timing choice to one frame](paired_slots/README.md) | Checking both possible positions gave 1.90% bit error at 3% simulated attenuation. | Fixed timing gave 1.39% error. No adaptive method repeated a 20% gain near threshold on 32 stars or the laser. |
| Require changes at learned boundaries in a moving echo | A [boundary check](echo_edges/README.md) rejected all four smooth imitations and kept 76/96 chaotic trials at 40% amplitude. | Random references worked as well. A deterministic counter passed 16/96 times without an external message. |

## Survey results

| Test | Sample | Sufficient coverage | Repeated as predicted |
|---|---:|---:|---:|
| [Changing pairs of radio envelopes](findings.md) | 6 stars | 2 | 0 |
| [Same radio test on a new sample](extension/README.md) | 14 multiplanet systems | 6 | 0 |
| [Radio pairs with unknown duration](blind_radio/README.md) | 8 of those 20 stars | 8 | 0 |
| [Pulse intervals](intervals/README.md) | The same 20 stars | 18 with a long enough target sequence | No forecast qualified |
| [Two possible updates of optical brightness](optical/findings.md) | 248 stars | 178 | 0 |
| [Learn the optical period and the update rule](optical_blind/findings.md) | 93 of those stars | 70 | 0 |
| [Radio clock, magnitude law and parity](joint_radio/README.md) | 20 stars | 756 of 896 sequence–tile combinations | 0 |
| [Optical clock, magnitude law and parity](joint_optical/README.md) | 775 stars | 585 stars with 2,029 usable follow-up sectors | 0 |
| [Learn radio symbol restrictions](grammar_radio/README.md) | 20 stars | 758 of 896 sequence–tile combinations | 1 before follow-up, 0 after |
| [Learn optical symbol restrictions](grammar_optical/README.md) | 182 additional systems | 170 with three usable visits for memory, 171 for framing | 1 stellar pattern, 0 frames |
| [Two possible next radio peak areas](return_radio/README.md) | 20 stars | 5 combinations with enough peaks, all in one contaminated band | 0 |
| [Balanced order and short-horizon dynamics](return_optical/README.md) | 138 new active stars and 182 earlier hosts | 284 for dynamics, 286 for rolling order and 283 for frames | 0 primary, 3 weaker stellar patterns |

The samples overlap. The original 168 Green Bank scans contributed 240.52 seconds on target. Disjoint portions of those same files added 34.36 seconds for [GJ 180](#a-check-on-gj-180), 68.72 seconds for the eight-star search, 160.35 seconds for the joint test, 186.12 seconds for symbol restrictions and 160.35 seconds for peak areas. In total we used **850.40 seconds on target** plus equal comparison time before masking, calculated before rounding. These scans and TESS photometry store intensity. They cannot recover the electric-field phase. The separate [complex-voltage control](return_phase/README.md) is excluded from that accounting.

## Can an unfamiliar code look random?

Yes. With three levels, each pair can permit two of the three possible next levels. A fair choice can carry one bit while all nine adjacent pairs occur equally often in the population. Longer histories then reveal a restriction. An autonomous random process can follow exactly the same rule. The mathematical companion in `Griboedow/chaos-attractor-lab` derives a conditional comparison that preserves every adjacent pair count (`docs/frontier-grammar.md`).

On the earlier 775 stars, 17 longer-memory patterns beat two sets of randomized controls. Each lost the crossing after removing either [periodic variation](grammar_optical/periods.md) or [predicted transit windows](grammar_transits/README.md). In new simulations on different stars, rejecting spectra dominated by a few frequencies removed 35 of 38 smooth or multimode mimics while keeping all 82 exact recoveries. [WASP-18](grammar_optical/README.md#an-untouched-star-that-still-passed) shows why even that improvement needs a separate transit check.

**The chaotic perturbation gave no clear advantage in this receiver.** In [128 paired transmission simulations](grammar_optical/README.md#did-the-chaos-help), a receiver with a known bit convention delivered 40.70% of all bits correctly with the perturbation, 42.01% after scrambling it and 41.43% without it. The comparison holds the symbol rule and measured energy fixed. It includes losses from gaps and failed acquisition.

## What can a receiver learn without a template?

In an earlier search we tested clock, nonlinear prediction and parity on the same extracted symbols. Brightness above or below a local baseline supplies a bit. Its distance from that baseline supplies a magnitude. On the first visit the receiver learns a nonlinear predictor of magnitudes and a parity rule for groups of bits. On later visits only timing and word alignment can change within the stated limits.

- **Radio.** Near 1,542.66 MHz, all 33 later observations with a strong peak near 4.615 ms had strong power at the same rate in the adjacent comparison direction. The [joint test](joint_radio/README.md) recovered 90 of 91 covered simulations at four times the background rms but only one at unit rms. Removing parity or substituting independent magnitudes eliminated joint recovery in these controls.
- **Optical.** At [HD 61518](joint_optical/README.md#the-apparent-code-at-hd-61518), six-bit even parity recurred despite a 27.5% change in the strongest estimated duration. At the original duration 537 of 705 checked words in six further sectors were all zeros or all ones. Every such word has even parity. In the [new sample](joint_visits/README.md), 271 of 272 additional TESS light curves were obtained only after the discovery forecasts were fixed.

## What did the earlier component tests show?

- **A clock can be common to several directions.** With 799 durations and 63 frequency tiles per field, [the radio search](blind_radio/README.md) selected one prediction per star. At 1,545.59 MHz, the 9.09 ms feature ranked in the top percentile in 16 of 24 comparison visits and 6 of 24 target visits on fresh samples. Shared interference is plausible. At unit rms the same search recovered 55 of 64 simulated chaotic pairs and 54 of 64 pairs made from copied noise.
- **A learned rule has to transfer.** The [optical search](optical_blind/findings.md) measured the period separately in each sector between 5 and 24 minutes. We fixed a nonlinear predictor on the first sector. Even the closest observed period estimates differed by 1.43%, outside the 0.5% tolerance. With added signals from two unfamiliar maps, recovery was 16/48 at 0.3% peak brightness and 31/48 at 1%. Periodic and shuffled controls passed the clock test 67/72 times and the combined test zero times.
- **A timing rule needs resolved peaks.** In [the pulse search](intervals/README.md), 266 target and 331 comparison window–tile combinations had enough peaks to test consecutive intervals. None fit the two predicted branches. At six times the background rms the receiver recovered 198 of 236 covered simulations, or 198 of all 280 attempted. At 4.5 times the rms it recovered none. HIP 62207 and HIP 78459 each recovered all ten six-rms trials.

The mathematical companion in `Griboedow/chaos-attractor-lab` gives the assumptions for learning a period through fixed propagation delays, identifying a blurred skew tent and testing parity separately from predictability (`docs/blind-clock/manuscript.md`). It also shows how two receivers can synchronize while tracking the wrong trajectory (`docs/frontier-clock-sync.md`) and how persistent signs mimic a code (`docs/frontier-clock-code.md`). With unknown clock scaling only the received period is directly observable.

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
