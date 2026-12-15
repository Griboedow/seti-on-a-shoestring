# Could a weak shutter use an irregular source?

**Yes in a laboratory replay, under a specific constraint.** Suppose a device can dim an existing bright source briefly but cannot send the receiver a copy of the source waveform. A receiver can estimate the next intensity from recent unmodified samples. It can then look for light missing at a known instant. The less prediction error, the shallower a dimming can carry a bit.

![Comparison of the attenuation needed for 10% bit error and changes in prediction cost on five Kepler stars](receiver.png)

## Measured laser, simulated shutter

We [tested](design.md) a recorded chaotic far-infrared laser at one bit per 17 samples, with 1% added log-gain noise. A local predictor fitted to similar past histories needed **7.68% and 7.29% attenuation** to reach 10% raw bit error in the two later sections. The calibrated linear predictors needed 27.72% and 27.14%. None of 39 unknown pseudo-random waveforms with the same intensity distribution and similar spectra came close. Their median required depths were 61.43% and 59.65%.

The benefit depended on the available reference. An exact shared pseudo-random sequence needed only about 2.5% attenuation. A repeating waveform learned from pilots needed 2.6%. If an engineer can choose the source, predictability can be obtained more simply. The recorded laser was an existing benchmark. We measured a receiver advantage on that data. We did not actuate a laser or measure an energy saving.

* In [two simulated 120-bit packets](packets.csv) with 10% attenuation, the local receiver made 15 errors in 240 bits. The linear receiver made 73.
* [Losing the eight latest reference samples](comparison.csv) raised the local depth to 12.10% and 10.03%. With 5% added gain noise the one-step depths reached 18.18% and 17.98%.
* In a separate [photon-count simulation](photons.csv) at 10% attenuation, local errors rose from 7–8% to 18–19% when the mean training count fell from 10,000 to 1,000 per sample.

## Did that advantage transfer to the sky?

**No.** We froze receiver choices before downloading two fresh Kepler windows for each of five variable stars. Across 69,129 valid one-step predictions in two reductions of the same observations, the linear receiver needed less attenuation in 18 of 20 star, epoch and reduction comparisons. Only V1104 Cyg in the last window favored the local predictor, by 3.7% in simple aperture flux and 4.1% in corrected flux. No star met the 20% repeated-gain threshold.

A [separate search](sky.md) tried dimmings on 20, 30 and 40 minute clocks. None of the five [frozen forecasts](forecast.csv) showed positive excess in either [later](B_test.csv) [window](C_test.csv). At 5% depth the search recovered 24/24 simulated clocks on the two pulsators and 0/36 on three flickering binaries. Ordinary alternating dimmings also passed some checks. The experiment cannot identify a message from dimmings alone.

[Methods, checks and replay](checks.md) · [Laboratory results](laboratory.csv) · [Sky sensitivity](sensitivity.csv). Run `python verify.py` here for offline verification.
