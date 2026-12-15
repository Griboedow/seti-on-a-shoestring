# Results by question

[Project](README.md) · [Ideas](IDEAS.md) · [Prior work](SKIPPED.md) · [Archive](ARCHIVE.md)

Each entry links to the data, methods and limits of a test.

## Radio signals

| Question | Strongest check so far |
|---|---|
| [Do eight published radio candidates disappear in other directions?](ridges/findings.md) | Six show clear power on the predicted paths between target visits. Two are sensitive to the assumed drift. A second band independently predicts the trajectory of MLc6. |
| [Does a different extraction give the same answer?](offcheck/findings.md) | Six predicted paths rank first in the combined comparison scans. All 196,608 MLc6 comparison pixels match the original telescope archive. |
| [What about the two fast drifts, MLc1 and MLc2?](fastdrift/README.md) | A radio frequency grid inferred from distant bands predicts MLc2 and a second sideband. MLc1 is about 100 Hz wide. Its origin remains unclear, with no independent link to the star. |
| [Does the 1,375 MHz prediction transfer to other signals?](ridges/findings.md#can-the-same-recipe-predict-four-other-candidates) | It predicted nine of twelve target frequencies within one channel. All three misses were for MLc7, where clipping distorted the reference. |
| [Are two drifting radio lines tied to one clock?](multiplets/findings.md) | The clock inferred at HIP 4845 predicted 12, 13 and 11 harmonics while the telescope pointed elsewhere. |
| [Could two radio carriers identify Earth as the addressee?](twoframes/findings.md) | Of 1,997 stars, two matched. All 23 pairs fall on regular 1 kHz grids in known interference bands. |
| [What if the source is a comparison star?](returns/findings.md) | Of 188 stars, 115 served only as references. No pair survived all cuts. Eight predictions tested below the catalogue threshold yielded no steady or brief return. |
| [Can a strong radio line predict a missing one?](offset/findings.md) | In ten other directions the predicted copy of a line near 1,692 MHz ranked first of 2,551 placements every time. Its median relative power was 7.91% against a forecast of 8.02%. |
| [Does the Doppler drift match a known planet?](carriers/findings.md) | All 931 three-visit radio matches also appeared in other directions. The strongest group followed navigation frequency ratios. |
| [How accurately can we follow HD 219134 through six months?](velocities/findings.md) | Optical velocities predict stellar motion to within a few Hz under the fitted model. The uncertainty for the planets reaches thousands of Hz, far larger than a radio channel. |
| [Can we detect a faint radio line before the catalogue threshold?](eight/findings.md) | No HD 219134 prediction passed. The best stellar frequency had positive contrast on seven of eight dates, then finished below all six comparisons on an extra date. |
| [What if the orbit is uncertain?](hydroxyl/findings.md) | Across 59,411 possible trajectories of HD 219134 b, one line had positive contrast in 16 of 16 pairs. It repeated in only two of eight reserved pairs. No line passed either check. |
| [Can one radio signal look like several?](hydroxyl/recovery.md) | We recovered 29 of 60 artificial lines. Thirteen false orbital solutions passed on the same eight dates and failed on a separate date. |
| [Can two Parkes events predict a wider pattern?](southern/comb.md) | Seventeen of 128 predicted frequencies near 3,427 MHz have strong lines. Combining those frequencies reveals a peak in all three reference scans away from Fomalhaut. |
| [Did a transmitter near Fomalhaut compensate for our orbit?](southern/findings.md) | None of 16 emission predictions passed. An unexpected [dip at the exact harmonics](southern/deficit.md) also missed its follow-up threshold. Ordinary starlight is far too faint to explain it by absorption. |
| [Does the last unexplained fast drift, MLc1, have distant copies?](trace/README.md) | No convincing relative appeared in 17 additional bands. Two new copies of a known interfering line did appear. MLc1 remains unlocalized and the most flexible search had poor sensitivity. |
| [Did MLc1 repeat three days later?](revisit/findings.md) | All three sky-frame forecasts gave negative responses on HIP 13402. The strongest positive response came from a pointing 8.11° away. The same test recovered 445 of 456 full-strength replays. |
| [Do 510 stars share a carrier in their own rest frames?](network/findings.md) | The six-star peak falls inside an attenuated band and is unexceptional after velocity permutations and search correction. |
| [Could a changing radio envelope arrive in pairs?](chaos/README.md) | Of 20 stellar fields, eight met the validation coverage rule. No forecast passed. Copied noise and a copied chaotic reference were equally detectable in the pilot at one local rms. |
| [Did the 11.185 ms match toward GJ 180 persist?](chaos/README.md#a-check-on-gj-180) | Only two of 12 new groups showed a positive match above the comparison. Adding a signal at half the local rms raised this to 11 of 12. |
| [Can we find radio pairs without the clock?](chaos/blind_radio/README.md) | No forecast held up on eight stars. A 9.09 ms delay near 1,546 MHz ranked in the top percentile on 16 of 24 comparison visits and 6 of 24 target visits. |
| [Do a clock, a nonlinear law and a code recur together in radio power?](chaos/joint_radio/README.md) | No joint matches in 756 usable sequence–tile combinations across 20 stars. All 20 persistent clocks failed the comparison-direction check. |
| [Can we learn a radio code from short symbol histories?](chaos/grammar_radio/README.md) | One of 758 combinations repeated. On new blocks the HIP 112190 rule passed two of three visits there and all three toward HIP 68469. |
| [Can one pulse interval predict the next?](chaos/intervals/README.md) | No two-branch match appeared in 266 target and 331 comparison windows counted per frequency tile. At six times the background rms, 198 of 236 covered simulations passed. |
| [What survives averaging neighbouring samples?](chaos/half_sample/README.md) | Third moments rescued 46 of 64 simulated radio pairs missed by the original shape test. Asymmetric random pulses also passed. |
| [Does normalization help with changing strength?](chaos/moments/README.md) | At double strength the new shape test kept all 160 correctly located pairs. At unit strength a random process with memory passed both checks 62 times in 192 trials. |
| [Can random data match all four measurements?](chaos/moment_match/README.md) | A stochastic control matched the four population values exactly. At double strength the receiver gave it the same verdict as a chaotic signal in all 192 paired simulations. |
| [Can a fifth measurement separate them?](chaos/skewness/README.md) | At unit rms the shared skewness check kept all 128 tent passes and reduced the matched random control from 127 passes to eight. A different random control retained all 54 passes. |

## Optical spectra and reflections

| Question | Strongest check so far |
|---|---|
| [Could a reflection predict its own Doppler shift?](glint/findings.md) | At π Mensae c a 3.78-hour window gave 10.61 ppm in early TESS data and 0.88 ppm later. Only three of eight spectra had a positive response. Both tests had low sensitivity at 10.61 ppm. |
| [Did five optical lines move with π Men c?](doppler/men.md) | All five gave positive scores again, but shuffled orbits worked just as well. A pattern fixed at the observatory predicted the later spectra. |
| [Would an eccentric orbit reveal an emission line on K2-18 b?](doppler/k218.md) | Three fixed velocity curves selected fifteen optical peaks. None repeated in 51 later nights. Weak injected lines were usually missed. |
| [Does a faint optical line follow a planet?](doppler/findings.md) | Across 1,190 spectra of ten hosts and 16 orbital models for 13 planets, none of 80 predictions passed. Recovery varied strongly with the star and the strength of the inserted line. |
| [Can a clock predict a pattern in two colours?](teeth/findings.md) | A known laser left a matching imprint in the stellar channel. Three of seven usable follow-ups showed it strongly in both bands. None of the 48 planet predictions passed. |
| [Could our search find a real comb?](teeth/recovery.md) | We recovered 38 of 64 unknown combs at 0.1% peak light per line. In other cases the search identified harmonics or extra peaks from the spectral window. |
| [Do the three strongest patterns travel between telescopes?](prism/findings.md) | None repeated at the forecast spacing and phase in 230 nightly spectra at the VLT and Calar Alto. At 0.03% per line all three artificial patterns passed at their known settings. |
| [Does the K2-18 b clock repeat in Spain?](prism/k218.md) | At the exact HARPS setting, the blue band failed to repeat on 63 CARMENES nights. We recovered a simulated comb with peaks of 0.03% per line at that setting. |
| [How much does orbital shape matter?](ellipses/README.md) | On GJ 436 b a circular orbit misses the expected line by more than one resolution element on 130 of 135 nights. Neither the circular nor the eccentric search found a repeat. |
| [Does the strongest optical lead at GJ 1214 b repeat?](repeat/findings.md) | A line near 6764.762 Å ranked in the top 0.76% in the second set of 33 nights. Its response was negative on 73 further nights. |
| [Do distant stars share an eclipse clock?](restclocks/findings.md) | 3,678 of 2.39 million models met all cuts. Eleven pairs matched after a velocity correction, versus 10.9 expected. No network. |
| [Can four pulsations predict relative stellar velocities?](modes/findings.md) | Only 115 of 59,225 sources met the precision requirements. The minimum was 500, so the velocity test stayed closed. |
| [Do orbit-locked flashes recur?](facets/findings.md) | One of twelve predictions from 283 planets passed. [A misplaced transit mask](clockwork/findings.md) explains it. Adding only dimmings made 8/12 control stars pass. |
| [Did Kepler see the same peaks?](precedent/findings.md) | Four tests failed. An eclipse mask blocked the fifth. All four testable simulated signals passed at the original brightness. |

## Timing, transits and multiple planets

| Question | Strongest check so far |
|---|---|
| [Could steady beams look like flares?](footprints/findings.md) | Of 107 forecast crossings, 88 had coverage. None reached half the predicted peak in both reductions. We recovered 47 injected signals. |
| [Could two stars hide the same compact source?](midpoint/findings.md) | Fitted 4,065 binaries. None of 16 predicted step pairs repeated. We recovered 30 of 256 injected 1% signals on real data. |
| [Do stellar flares trigger a delayed repeat of their own waveform?](echoes/findings.md) | Seven TESS fields had enough flares for a two-epoch test. No selected delay reproduced. Sensitivity to weak copies was low. |
| [Would a slow chaotic intensity pattern recur?](chaos/optical/findings.md) | No predicted fold passed in two TESS sectors for 178 testable stars. With eight minutes per symbol, 10 of 24 simulated signals at 0.2% peak brightness passed at the right duration. |
| [Can we learn the optical period and the brightness rule together?](chaos/optical_blind/findings.md) | None of 70 usable TESS pairs showed matching clocks. At 0.3% peak brightness the receiver recovered 16 of 48 simulations with unfamiliar update rules. |
| [Does the same optical clock predict a brightness rule and a code?](chaos/joint_optical/README.md) | No joint match in 2,029 usable follow-up sectors on 585 stars. Only HD 61518 repeated a parity rule. |
| [Do unknown symbol rules repeat around nearby planet hosts?](chaos/grammar_optical/README.md) | Among 182 new systems, only Beta Pictoris repeated a memory rule across three visits. Its published pulsations reproduced the pattern. No frame repeated. |
| [Can ordinary stellar variability pass both randomized controls?](chaos/grammar_optical/periods.md) | Of 17 such development targets, 14 lost the crossing after subtracting periodic variability. The other three lost it under transit masking. |
| [What happens at the predicted planetary transits?](chaos/grammar_transits/README.md) | Six of eight earlier matched stars lost the effect when transit windows were removed. One retained it and one lacked coverage. |
| [Does excluding concentrated spectra improve recovery?](chaos/grammar_optical/README.md#rejecting-concentrated-spectra) | The extra cut removed 35 of 38 oscillatory mimics while retaining 82 of 82 correct recoveries. The transits of WASP-18 still triggered the receiver. |
| [Can a cooperating receiver read the simulated bits?](chaos/grammar_optical/README.md#can-a-receiver-read-the-bits) | At 1% nominal half span, ternary decoding made 2.71% errors among decisions and recovered 56.35% of all sent bits correctly, including losses. |
| [Does the chaotic component help deliver the bits?](chaos/grammar_optical/README.md#did-the-chaos-help) | No clear gain in 128 paired examples. Correct delivery was 40.70% with a skew-tent perturbation, 42.01% after shuffling and 41.43% without it. |
| [Are balanced four-sample orderings visible?](chaos/return_optical/README.md#two-forecasts) | No repeated rule in 286 usable rolling and 283 framed stellar records. At 1% on a synchronized grid the receiver recovered 12/24 rolling and 20/24 framed injections. |
| [Where does short-horizon predictability recur?](chaos/return_optical/README.md#where-did-some-of-the-physical-conditions-occur) | A laboratory laser met the full criterion. Three of 115 active stars and none of 169 hosts met a weaker one across three visits. |
| [Did the three stellar forecasts persist?](chaos/return_optical/README.md#every-additional-eligible-visit) | The weaker signature recurred in 55/56 extra visits. Removing the first adopted periodic templates left two. |
| [Why did TIC 269762258 retain two crossings?](chaos/return_optical/README.md#the-two-remaining-crossings) | A published 1.324600-day orbital template accounted for a median 88.8% of variance and removed both. |
| [Can radio peak areas follow two irregular branches?](chaos/return_radio/README.md) | Of 754 covered combinations only five had enough peaks. None passed. Tripling simulated pulse brightness failed to rescue the smaller drive. |
| [Can the receiver still see phase?](chaos/return_phase/README.md) | Complex samples in a Voyager 1 pointing recovered 64/64 synthetic sign reversals. Instantaneous powers stayed identical. |
| [When can a weak phase command work?](chaos/phase_window/README.md) | At eight model updates both signs were robust in all 120 overlapping phase pairs. Equal linear gain worked too. At twelve updates the guarantee vanished. |
| [Does the order of pulsar energies and pulse shapes recur?](chaos/pulsar_order/README.md) | None of four predictions held across 1,257 B0329+54 rotations. B2111+46 lacked two-band sensitivity. |
| [Does a spin clock repeat the electric field?](chaos/pulsar_field/README.md) | B1642−03 showed excess power in 78/96 corrected gates. The forecast phase increment failed both later blocks. |
| [Can an expanding phase rule predict new rotations?](chaos/pulsar_map/README.md) | The B1642−03 score fell from 0.491 to 0.090 and 0.037. Strong synthetic binary and message-free expanding processes both passed. |
| [Can two phase choices be separated from smooth fluctuations?](chaos/pulsar_map/README.md#can-smooth-fluctuations-be-separated-from-two-phase-choices) | At eight times background RMS, 37/64 simulated binary signals and 0/128 Gaussian controls survived. A repeating timer still passed 42/64 times. |
| [Does maser phase carry a repeated constraint?](chaos/masers/README.md) | Four of twelve OH windows in three fields had sufficient contrast. None repeated the predicted phase rule. |
| [Does the field carry a sign-changing echo?](chaos/signed_echo/README.md) | One of four OH lines passed discovery at 10.49 ms. Both later scores fell below the sidebands. At 40% amplitude, chaotic and random injections gave 40/96 and 42/96 exact recoveries. |
| [What would a passive second path cost?](chaos/signed_echo/limits.md) | For a 20% field copy at 1 AU, a favorable point-source model gives an 83 km equivalent aperture. A differential path rate of 3.14 cm/s cancels the ideal 2.86 s axis average. |
| [Where else is maser field phase accessible?](chaos/maser_targets/README.md) | Three OH lines passed new checks in the 2016 W3 recording. No additional field qualified in the archive and catalogue comparison. |
| [Does a moving signed echo recur in those three lines?](chaos/drifting_echo/README.md) | None passed. In accepted simulated 40% chaotic copies, motion tracking cut sign errors from 48.3% to 5.3% at known symbol times. Random references were similarly effective. |
| [Does the apparent echo clock require discrete switching?](chaos/drifting_echo/stress.md) | No. Smooth changes of relative phase passed 24/96 moving-path simulations without any symbol clock. |
| [Do transitions respect clock boundaries?](chaos/echo_edges/README.md) | The extra test rejected four smooth controls and kept 76/96 simulated 40% chaotic copies. A message-free Thue–Morse counter passed 16/96 times. |
| [Can a receiver predict a chaotic light source well enough to read weak dips?](chaos/reference_prediction/README.md) | The measured laser needed 7.3–7.7% simulated attenuation versus 27% with linear prediction and 2.5% with a shared template. No advantage repeated on five Kepler stars. |
| [Does an existing chaotic oscillator make a small drive change easier to read?](chaos/laser_control/README.md) | At 15 Hz, sign accuracy rose from 46–47% to 66% after 130 ms. The periodic circuit gave 67%. The drive continued throughout. |
| [Does an isolated optical input leave a readable response?](chaos/controlled_response/README.md) | At 250 ps the laser fired on 366/500 strong pulses, 0/500 weak pulses and 0/3,000 empty gates. Two-level accuracy was 56.9% versus 70.6% at the input. No matched chaotic regime was available. |
| [Did periodic dips recur on the five Kepler targets?](chaos/reference_prediction/sky.md) | None. The 5% depth sensitivity check recovered 24/24 simulated clocks on the pulsators and 0/36 on the flickering binaries. |
| [Is it worth waiting for a more predictable sample?](chaos/state_slots/README.md) | No repeated 20% gain among 241 TESS stars. No selected-time dimming excess among 276 with adequate dip trials. |
| [Can a receiver find the same slots in slightly different light?](chaos/state_slots/README.md#can-independent-receivers-find-those-times) | Of 70,409 simulated 3% symbols, 49.34% of slots matched after adding receiver noise at 5% of the calibration scatter. |
| [What if both parties share a frame clock?](chaos/paired_slots/README.md) | Checking both positions gave 1.90% bit error over 48,808 TESS frames at 3% simulated attenuation. Fixed timing gave 1.39%. No repeated adaptive gain near threshold. |
| [Can the OH cloud in front of B1641−45 relay small changes?](chaos/stimulated_oh/README.md) | Seven positive date estimates, neither pool above threshold. No alternation. A 5% amplifier adds only 0.05% of the original power for a 1% seed change. |
| [Can a pulsar reuse a moving interference fringe?](chaos/scintillation/README.md) | The B0834+06 scattering arc persisted. A 119 µs fringe gave 0.5° phase error in the next window, then weakened. No phase forecast survived both checks. |
| [Can a giant pulse identify its scattering tail?](chaos/parallel_reference/README.md) | B1937+21 prompt and tail voltages gave 72/94 correct pairings versus 40/94 for total intensity. Natural linear scattering can supply the phase reference. |
| [Can an irregular pulsar supply a common count?](chaos/paired_pulses/README.md) | On digitized Parkes and FAST data for J0953+0755, two 48-bit reference methods each found 20/20 intact frames. Deleting a pulse near either edge made its frame start ambiguous. |
| [How long can the phase reference be reused?](chaos/reference_age/README.md) | Across 744 held-out B1937+21 pulses at least 30 s after initial calibration, updating the template raised expected signs from 334 to 618. No two-band sign pattern passed. |
| [Can the receiver learn on modulated data?](chaos/reference_age/README.md#can-the-receiver-learn-on-already-modulated-data) | A sign-invariant receiver with one labeled orientation per section read 764/1,131 simulated signs, versus 585 using unknown pilot signs and 923 with clean training. |
| [Can successive giant pulses remove calibration pilots?](chaos/differential_tail/README.md) | Direct overlaps gave 624/1,094 expected differential signs on new events. Neither date met the accuracy cuts. No common two-band pattern appeared. |
| [How much calibration is useful?](chaos/pilot_budget/README.md) | Reserving 12 of 32 events left 734 sign decisions at 67.7% versus 278 at 75.2% with 24 pilots. Selecting bright pilots improved the template more than it improved the remaining data. |
| [Could an emitter control the tail phase separately?](chaos/path_geometry/README.md) | At 528 µs geometric delay, a direct path and one deflected ray would cross a foreground screen 8.11 AU apart, or 17.79 AU at midpoint. The measured gates do not locate the rays. |
| [Can more frequencies save pilots?](chaos/band_diversity/README.md) | On 740 B1937+21 events, eight bands and four pilots gave 506 expected signs versus 480 with two bands and twelve pilots. Eight bands and twelve pilots gave 608. Neither date passed the shared sign rule. |
| [Can signs distinguish a chaotic phase from fair bits?](chaos/phase_magnitude/README.md) | The quadratic map has exactly fair independent signs under its invariant law. Full phase predicts two signs ahead in the ideal model. On measured echoes, 0/32 map injections passed. |
| [Can slower phases recover that rule?](chaos/phase_repeats/README.md) | Six pulses per state raised simulated sign recovery to 89.6% but left just 18–19 two-step pairs per date. With independent Gaussian angle errors, both horizons passed 30/32 times at 20° and 0/32 at 30°. |
| [Do two OH lines share a polarization clock?](chaos/line_polarization/README.md) | No transfer to either later W3 stretch. At ±90° the simulation found all 128 durations but misplaced 82 origins by half a symbol. |
| [Can the receiver resolve the two clock phases?](chaos/clock_phase/README.md) | On new ±90° trials, 128/128 correct clocks versus 51/128 before correction. Additional checks kept 120. No transfer in four new 2017 W3 stretches. |
| [Why did the 22.37 ms polarization clock recur?](chaos/clock_phase/selection.md) | The longest width also won 772 of 798 fits after shifting one line in time. |
| [Can one polarized line serve as a reference for the other?](chaos/polarization_angle/README.md) | Neither clock repeated. Averaging vectors first gave 64/64 strong simulated recoveries with either map or random signs. A single-band phase fault remained indistinguishable. |
| [Can neighboring frequencies cancel a drifting delay?](chaos/maser_phase_control/README.md) | W3(OH) showed no repeated rule. With long averaging the receiver recovered 64/64 strong simulations and 0/64 when only half the selected component rotated. |
| [Do two bands of FRB 121102 switch polarization together?](chaos/polarization_clock/README.md) | No confirmation in four fresh bursts. The selected long clock lacked exposure. Four strong windows retained 88–99.5% integrated linear polarization. |
| [Does the polarization of FRB 20220912A peaks follow a phase rule?](chaos/source_phase/README.md) | No transfer across 139 peaks. Injected 12° rotations passed 64/64 times on whole peaks and 0/64 on a modeled narrow contribution with median intensity share of 6–7%. |
| [Can two observatories derive the same reference from one flash?](chaos/two_sites/README.md) | After correcting the Nançay frequency order, peak correlation reached 0.985. Away from the peak, 125/233 signs agreed at 64 µs cadence and only two slots cleared both thresholds. |
| [Can four chosen bits survive a lost phase measurement?](chaos/word_channel/README.md) | An initial parity condition raised simulated whole-word recovery from 50.4% to 63.1% and 48.9% to 63.2% on two FRB backgrounds. Its lead over a periodic generator missed the five-point threshold on the second. |
| [Does higher peak contrast help at Vela?](chaos/isolated_peaks/README.md) | Across 211 peaks the median estimated excess was 35–38%. No phase rule passed. Parity improved simulated one-loss recovery over the original map by 5.5 and 1.1 points, missing the transfer criterion. |
| [Can a different fifth sign protect the four readings better?](chaos/word_bank/README.md) | Of 65,536 assignments, 256 avoided single-loss ambiguity and 32 attained the largest minimum separation. Parity was among them. The best on each measured background gained at most 0.55 percentage points. |
| [Do irregular stellar periods carry timing grids?](chaos/stellar_timing/README.md) | No grid repeated in 1,761 intervals. Simulated 192 s steps changed the interval spread least on V445 Lyr. A message-free grid and detector rounding could both pass. |
| [Do later bursts follow a rule for postponing release?](chaos/burst_timing/README.md) | No transfer in 1,107 test pairs from two new FRBs. A single-slot rule without data fooled the original detector in 80/80 trials. |
| [Does reserving a timing slot remove this ambiguity?](chaos/burst_timing/extension.md) | It rejected 60/60 single-slot imitations, with no transfer in 509 archival test pairs. At 20% simulated loss only 40–47% of transmitted choices were recovered with correct context. |
| [Did FRB 121102 repeat its fluence rule or clock?](chaos/repeat_frb/methods.md) | Neither transferred to 597 later FAST events. The empirical probabilities were 0.446 and 0.444. |
| [Did a coherent field copy recur in other bursts?](chaos/repeat_frb/README.md) | Green Bank voltages gave 0/4 confirmations of the selected 163.84 µs delay. At 20% field amplitude the simulation recovered 64/80 copies. |
| [Does X-ray phase constrain brightness paths?](chaos/accretion/README.md) | Only Vela X-1 retained its known orbital clock and relative phase. No path rule passed in 18 binaries. |
| [Do accreting pulsars carry four-spin words?](chaos/xray_pulses/README.md) | No transfer in 6,101 NICER spins of Her X-1 and Cen X-3. Refitting the gate recovered 31/40 simulated visits at 20% targeted attenuation and 0/40 at 10%. |
| [Can harmonic phases identify a common delay?](chaos/spin_harmonics/README.md) | No repeated rule in two NICER pulsars. Two paths can reproduce both phases. Harmonic magnitude separated simulated models at 45° on both targets but rarely identified a split at 22.5°. |
| [Why did HD 61518 look coded?](chaos/joint_optical/README.md#six-further-visits) | On six additional visits, 537 of 705 tested six-bit words were all zeros or all ones. The full parity check also passed at alternative durations on four visits. |
| [Did two stars time flashes to arrive together?](arrivals/findings.md) | No pair passed in 3,473 TESS trials. ZTF covered six full pairs and recovered three of six simulated 10% flashes. |
| [Could a timing pulse mark a second channel?](pilots/findings.md) | Three of 22 X-ray delays repeated. All three appeared in background fields and other stars. None significantly favoured the predicted photon order. |
| [Could one flash predict a second at the same star?](sync/findings.md) | Six strong peaks in 625 light curves matched the timing of a possible response to a gamma-ray burst. Random assignments produced 6.66 on average. No second response was confirmed. |
| [Do unrelated planets share a transit-depth sequence?](transits/findings.md) | The winning sequence failed independent extraction from Kepler photometry. |
| [Does TRAPPIST-1 brighten when two planets line up?](alignments/findings.md) | The early d → c pattern faded in six later windows. Pixel data traced two other spikes to the background. |
| [Does a planet resume its old transit schedule after a delay?](timing/findings.md) | Kepler-1312 b stood out among 168 planets. Measuring the later events again reduced the apparent 14-minute delay to less than a minute. |
| [Does alignment between two planets predict extra light?](relay/findings.md) | None of ten directions passed in 417 later episodes. [Narrow beams](relay_tests/findings.md) and [the choice of baseline](bias/findings.md) both reduced sensitivity. |
| [Would more precise orbits help?](nodes/test/findings.md) | A new model changed 11 of 20 windows at Kepler-11. Only one of four additional forecasts had enough observations in both halves. It missed the threshold. |
| [Do flashes mark both ends of a possible journey?](passage/findings.md) | No schedule passed in 293 measured trips. At Kepler-524, departures in quarter 14 looked bright until we checked the eight trips whose arrivals could not be measured. |
| [Did Kepler-27 brighten when two planets lined up?](aperture/findings.md) | A later contrast beat 9,999 shifted schedules but lacked coverage and an early repeat. One-minute data show the star was already fading. Allowing a slope reduced the apparent contrast from +646 to +21 ppm in the images. |
| [Can the same effect appear on a different star?](common/findings.md) | There was no common flash among 72 neighbours. On Kepler-261 the same mask changed a −11 ppm residual to +474 ppm without changing any recorded flux. [Forty other windows](nodes/test/mask.md) confirm the predicted link with brightness trends. |
| [Did K2 count the 28 dips of HD 139139 during readout?](smear/findings.md) | The direct image recovers the dips in raw and calibrated counts. The extra rows lack sensitivity. They recovered only 19 of 256 artificial copies with refitted masks. |
| [Did Gaia catch HD 139139 dimming on just one star?](gaiapair/findings.md) | Three other dimmings on B occurred at a suspect scan angle. In [all 30 eligible comparison pairs](scanpairs/findings.md) the apparent variability increased at that geometry. Gaia missed the times of the 28 K2 events. |
| [Do the published orbital solutions predict later flashes?](nodes/test/findings.md) | Three of four directions lacked coverage. The fourth missed the required rank. |
| [Do the dips remain without the saturated column?](halo/findings.md) | The direct image recovers 88% of the nominal depth on common exposures. The remaining pixels recover 9%. A column fault is possible. [Actual planet transits](halo_control/findings.md) can also lose much of the signal. |
| [Could different objects cross HD 139139 twice in one orbital plane?](randomclock/findings.md) | Only two disjoint pairs of dips fit the geometry. Randomized catalogues did as well or better in 49,115 of 49,999 trials. |

## Infrared surveys and other systems

| Question | Strongest check so far |
|---|---|
| [Could NEOWISE see an orbit reversed in infrared?](counterorbit/findings.md) | Only six of 3,743 precise Gaia orbits cleared the sensitivity cut. We stopped before retrieving infrared positions. |
| [Does the power missing from a giant return as heat?](seismic/findings.md) | Seven of 7,194 giants met the dimming cuts. All seven fell below the 22 μm minimum for heat at 150–450 K. |
| [Do both stars show infrared excess more often after a flyby?](encounters/findings.md) | Both were unusually red in 11/7,434 past and 13/7,842 future encounters. No detectable increase (p = 0.671). |
| [Do both members of a wide binary have excess heat?](twins/findings.md) | None of 390 systems passed both cuts on both stars. |
| [What produced the excess near the companion of HD 202410?](companion/findings.md) | A known neighbour probably cannot explain it all. Ten exposures span only 0.86 days, and dust or a closer background source remain plausible. |
| [Did the companion fade as it moved?](secondary/motion.md) | Most of the apparent fading follows the changing source separation. The [southern neighbour](secondary/neighbor.md) contributes [about 0.8%](secondary/w2.md) at 4.6 μm and would have to be unusually red to explain the entire 12 μm excess. |
| [Does the 2010 excess near HD 202410 B predict the new spectrum?](secondary/findings.md) | A 600 K prediction is close under the original stellar calibration. Changing the calibration reduces the inferred excess to about 1% or less. |
| [Does the prediction survive closer optical matches?](photosphere/findings.md) | HD 202410 B ranks ninth of 20 at 4.45–4.98 µm. The earlier 12 µm excess remains about 33%, with unresolved origin. |
| [Does the variable infrared light at LHS 1817 come from the binary?](shortwave/hosts/findings.md) | Its variable 12 μm light falls near the binary. This exploratory outlier was outside the primary sample of 312 stars. |
| [Does the infrared light rise during optical dips?](reprocess/README.md) | In 49 of 56 events both infrared bands faded. Two simultaneous rises above 2% occurred at different young stars. Neither repeated. |
| [Do warm sources switch back to fixed infrared levels?](switching/findings.md) | None of the three stars returned to both levels often enough. The test recovered just 35 of 781 artificial 5% steps. |
| [Does the reported cool excess at Gaia DR3 2981818948336660224 explain the new spectrum?](lowmass/README.md) | The blended pair is brighter near 5 μm than a simple model predicts. The known neighbour contributes less at longer wavelengths. The stellar calibration is uncertain, and a second 12 μm visit was inconclusive. |
| [Does the proposed sulfur signature on K2-18 b repeat?](atmospheres/findings.md) | Two more JWST transits reproduce a broad feature explained by an atmosphere containing methane. The more distinctive DMS signature fails the multi-band check. |
| [Are hidden companions unusually common?](companions/findings.md) | Three of 53 infrared outliers versus 10 of 212 controls. C48’s 130-day motion survived an astrometric test. Weak spectra could not confirm it. |

## LHS 1817

| Question | Strongest check so far |
|---|---|
| [Do magnetic binaries share the infrared behaviour of LHS 1817?](magnetic/findings.md) | AM Herculis shows similar timing but a redder variable component. The 4.6 μm variation at LHS 1817 declined sevenfold, more than in 84 usable controls. Only one magnetic comparison had high sensitivity in both bands. |
| [Could gas captured by the white dwarf power the changing infrared light?](energy/findings.md) | Efficient capture could supply enough energy. Two Swift exposures recorded five hard photons against 35.2 expected from one steady hot shock. The observations miss the 2010 infrared episode. |
| [Can the orbital sampling explain the infrared excess?](phase/findings.md) | LHS 1817’s infrared colour changed in 2010. The observing schedule accounts for little of the excess, and the same modulation weakened in later years. |
| [Did optical light change with the infrared in 2010?](redlight/findings.md) | At the predicted phase, 456 red optical measurements give less than 0.3% modulation in both seasons. WISE saw about 5.7%. The closest observations were eight days apart. |
| [Could dust survive where its temperature matches the excess?](ring/findings.md) | A grey dust ring at the inner edge of stable circumbinary orbits can reproduce the WISE colours. The data allow a wide range of radii and grain properties. |
| [Can the red dwarf heat one side of the ring as it moves?](rim/findings.md) | At the reference mass the best complete rim reached 63% of both observed amplitudes within one error scale of the mean colors. A patch can vary more strongly. |
| [Does the infrared peak arrive too early?](epoch/findings.md) | Updating the period by 0.108 s put the peaks within uncertainty of conjunction. An unused TESS sector gave optical phase 0.247 against a forecast of 0.250. |
| [Could ordinary spots cause the infrared variation?](tides/findings.md) | With the measured 4.6 μm modulation, a rotating surface with temperatures of 2,600–3,600 K gave at most 4.81% at 12 μm under the adopted radiation law. Twelve simultaneous scans gave 11.52%. |
| [Was LHS 1817 unusually bright before WISE?](longwave/findings.md) | Spitzer measured 8.22 ± 0.64 mJy at 24 μm in 2008. This is roughly 30% above matched stars and below the 10.69 mJy [constant-ring prediction](ring/predictions.md) after colour correction. |
| [Did LHS 1817 leave a warm source behind as it moved?](binary/findings.md) | At the old position, SPHEREx measures +0.11 mJy after a local control, against 4.39 mJy predicted for a fixed 582 K source. The large 2010 modulation also failed to recur. |
| [Does the current spectrum of LHS 1817 match the 2010 dust model?](colour/findings.md) | The broad 4.45–4.98 μm flux was 0.35% above matched stars in SPHEREx DR1. The model predicted 4.27%. The red end of the spectrum rises in both releases. |
| [How unusual is the rise beyond 4.8 µm?](edge/findings.md) | It exceeded all 85 new stars over DR1. Two individual seasons elsewhere rose more. Changing aperture affected the rank. CO did not predict the order. |
| [Can ordinary stellar chemistry account for the rise at LHS 1817?](absorption/findings.md) | Strong carbon monoxide absorption near 2.3 μm follows a relation with sodium tested on another 40 stars. A simple model explains only part of the change near 4.8 μm. |
| [Does the 2010 oscillation extend to 3.4 μm?](wings/findings.md) | Removing saturated pixels did not reveal the predicted oscillation. The same procedure missed part of a known signal at 4.6 μm, so the shorter-wavelength test is inconclusive. |
| [Which star produces the hydrogen emission at LHS 1817?](chromosphere/README.md) | The line moves with the red dwarf. The later calcium spectra showed no convincing enhancement at the phase of the 2010 infrared signal. |
| [Can we measure the orbit of LHS 1817 across the sky?](wobble/findings.md) | The first 50 Gaia visits predicted the next 64. The position error fell from 0.265 to 0.092 milliarcsecond. The companion mass depends on its share of the light. |
| [How much light does the white dwarf contribute?](photocentre/findings.md) | A hydrogen atmosphere model gives 7.3% of the Gaia G light. Accounting for that light raises the estimated mass from 0.68 to 0.80 solar masses. The same Gaia data allow a range of light ratios. |
| [Can the blue spectrum distinguish magnetism?](zeeman/findings.md) | Only 54% of test mixtures were classified correctly. The spectrum supports a white dwarf contributing 7.8% of the G light. |
| [Can Hubble resolve magnetic absorption?](balmer/findings.md) | The wing test ranked known magnetic stars correctly in 44% of comparisons. We left the target unopened. |
| [Can different thermal zones fit the infrared variation?](radiance/findings.md) | Two temperatures fit 4.6 and 12 µm. Dust emissivity changes the temperature inferred. The cause of the repeating variation is open. |

## Work in progress

- [Projected paths](crossings/protocol.md) predict two stellar observing windows without selecting a flare first.
- [M5 spectral matches](sodium/protocol.md) test whether the red rise at LHS 1817 repeats in other stars across two releases.
- [Eclipse colours](reversal/protocol.md) test whether the same event removes light at 3.4 μm and adds it at 4.6 μm.
