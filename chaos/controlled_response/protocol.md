# Can fixed gates read a past laser stimulus?

The [source audit](sources.md) identifies an excitable laser driven by 4 ps optical pulses 10 ns apart. Our main hypothesis is that a larger pulse can be distinguished from a smaller one using the shape of the response at fixed times more than 150 ps after the excitation, even when changing the laser gain current. The two optical attenuator settings are 8 and 10 dB. The nominal ratio of their incident energies is 1.585. Settings apply to whole trains. We test discrimination of measured conditions, with no assumption that the experiment sent data.

## Split and timing

Use the 1.2 V reverse-bias runs. All choices use the 49.0 mA development current and published information, including the authors' delays. Hold out the other five gain currents, 49.4, 49.8, 50.2, 50.6 and 51.0 mA, in both acquisitions. Pin the [development data and code](lock.json) before retrieving those waveform members. The local lock has no external timestamp.

The real-time acquisition of Fig. 6 gives 100 consecutive periods per waveform on August 9. The Fig. 7 random interleaved sampling (RIS) acquisition on August 12 supplies three traces per condition. Average each RIS trace's two displayed periods and count it as one observation. Never pair separate input and output traces as individual shots. Compare aggregate readouts at the same nominal level. For both acquisitions use the Fig. 7 scope time origins of 1,750 ps for input and 7,317.6 ps for output. No re-alignment on the reserved records.

Subtract each trace median. A gate averages five linearly interpolated voltages at 25 ps spacing over 100 ps. These are interpolated quadrature points and are not independent samples. Use the nominal timing for all decisions. Also report common shifts of −50, −25, +25 and +50 ps as sensitivity checks. Never choose a different shift by its performance.

## Does excitation persist in the gap?

At 8 dB, require a 35 mV output threshold to fire on ≥80% of observations at +250 ps. At the same level it must fire on ≤5% at time zero. Require ≤5% false triggers in each of two controls.

* For the weak pulse, use the +250 ps gate at 20 dB attenuation.
* For empty times with the same acquisition chain, pool −1,500 and +1,500 ps across the three settings. These are between external pulses, including an interval after the typical refractory time. This does not substitute for randomized, same-phase omissions.

Require the absolute median 8 dB input reading at +250 ps to be ≤25% of its absolute median at zero. Record the measured ratio even if this fails. Different path gains prohibit interpreting voltage ratios between detector channels as optical energy gain.

## Can one read the input level?

Let E and L be the +200 and +350 ps output gates. If neither reaches 30 mV, count a failure for the known condition. Otherwise classify as 8 dB when E−L > 0.20 (|E|+|L|) and as 10 dB otherwise. Score balanced accuracy across both conditions. Require ≥70% and at least ten percentage points above **both** a 4 mV immediate output threshold and the same two-gate receiver on an ordinary copy of the input delayed 250 ps and scaled by 50. This copy is a specific linear control, with gain approximating the pilot voltage scale. It is not an optimized linear receiver.

For a practical advantage additionally require five percentage points above a direct 1.2 mV threshold on the input monitor at zero. Claim transfer only if every held-out real-time current meets the corresponding criterion. Report the RIS replication separately. A pulse response and two-level discrimination are distinct findings.

A secondary check allows recalibration at each current. Compute the median of the normalized early-minus-late feature among responding RIS traces separately at 8 and 10 dB. Use the midpoint and their ordering on the separate real-time series at that current. Missing RIS classes make that calibration undefined. This uses the measured levels at the new current and cannot rescue a failed fixed receiver.

## Interpretation

Consecutive cycles share the same stimulus setting, optical hardware, gain and trigger. They estimate within-train performance, not the number of independent commands. Even a successful trigger can come from ordinary threshold excitation or a delayed pulse copy. The experiment contains neither a certified chaotic counterpart nor matched injected upstream noise. No claim about chaos-specific gain, energy per delivered bit or detection of a hidden message follows.

