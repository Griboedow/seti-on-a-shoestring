# What remains after a short optical input?

**A delayed spike was measurable. A fixed receiver struggled to read the input level.** In [Puts et al.'s experiment](https://doi.org/10.1364/OE.560596), an excitable laser received optical pulses about 4 ps long at 10 ns intervals. This leaves a quiet gap after each pulse, unlike the [continuous drive](../laser_control/README.md). The experiment supplies a physical example of threshold excitation. It cannot establish an advantage specific to chaos.

After calibrating on one gain current, we [froze the timing and thresholds](protocol.md) for five other currents. At 250 ps the real-time output crossed the 35 mV threshold in **366 of 500** cycles with 8 dB input attenuation, compared with 60 at the nominal injection time. The median input monitor reading at the delayed gate was 1.9–8.4% of its initial value. No crossings occurred in 500 weak-pulse controls at 20 dB or 3,000 empty timing gates. Three of five currents passed the complete trigger criterion.

![Delayed response and accuracy for two input levels at each gain current](pulse.png)

The two-gate receiver distinguished 8 from 10 dB attenuation in **569 of 1,000** real-time cycles. The direct input threshold gave 706 correct decisions. The output score rose to 80% on reconstructed waveforms, which combine repeated pulses and overstate performance on individual cycles here. Advancing every gate by 50 ps raised real-time accuracy to 68.6%. That timing check was separate from the primary result.

In a [wavelength control](wavelength.md), the input monitor peak increased by 21–27% at the longer wavelength while output crossings fell from 1,000 to 647 per 1,000 cycles. The effect diminished as the gain current rose.

These are consecutive cycles at fixed settings. The input and output channels do not identify matching individual shots. Empty times between pulses provide a background check. We found no randomized omissions or paired chaotic and periodic regimes with the required measurements.

[Source audit and attribution](sources.md) · [Results and replay](checks.md). Run `python verify.py` offline.

