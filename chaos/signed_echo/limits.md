# Which physical situation could make this attractive?

**The main advantage is sharing an unknown reference.** No remote copy of a chaotic trajectory and no long-term absolute radio phase are needed. The receiver can use a stable relative delay to compare two views of the same unpredictable field. That is attractive if a strong source and a second path already exist, the source cannot be recreated at the receiver, and rapid path control costs less than producing a new waveform. An ordinary noise source also serves. A simple backscatter interpretation has a severe size problem.

## The power needed for a second path

Consider a deliberately favorable thought experiment with a compact pointlike illuminator. Let r be the distance to a relay, A its effective collecting area and G its forward power gain on retransmission. Both paths to the observer are much longer than r and nearly equal in length. Suppose the illuminator gives the same radiant intensity in both directions. The relay collects A/(4πr²) of the isotropic source power. If the relay uses no extra power and redirects all of this into a beam, its on-axis received power relative to the direct field's power is at most A G/(4πr²) in this model.

Using the [NRAO aperture and gain relation](https://www.cv.nrao.edu/~sransom/web/A5.html) with the same effective area on transmit, G = 4πA/λ². Thus the received field amplitude ratio a is at most A/(λr). A switch must also put the reradiated power into the desired sign. Losses and unmodulated leakage make this estimate optimistic.

For λ ≈ 0.180 m and a = 0.20 the ideal equivalent circular aperture has diameter **82.8 km at 1 AU** or **828 km at 100 AU**. A 100 m dish at 1 AU would give a field ratio near 3 × 10⁻⁷ even under these assumptions. The [calculation](aperture.csv) includes the ratio of the aperture's usual 2D²/λ far-field distance to r. It reaches unity near a = 0.40, where a simple far-field calculation is no longer reliable. These are scale estimates, not required sizes for all kinds of transmitter.

A real W3(OH) spot is extended. [VLBA observations](https://arxiv.org/abs/astro-ph/0608098) suggest transverse dimensions of order 6 AU. A point-source estimate at 1 AU is only an illustration. Spot blending, beaming, wavefront curvature and spatial incoherence may prevent a relay and a distant observer from seeing the same field. The power argument changes completely for an actively amplified second path, for an oscillator split and recombined at its source or for a strongly suppressed direct beam. The existence of an OH line provides no evidence of any such device.

## Why the first receiver can miss a strong echo

Suppose a changing path adds a differential frequency f. The signed lag product rotates through 2πft. Squaring removes a ± sign but doubles that frequency. For ideal balanced signs and uniform averaging over time T, the retained second moment has magnitude |sinc(2 f T)| with sinc(x) = sin(πx)/(πx). The [drift calculation](drift.csv) uses the 2.863 s span of one test partition. A path change of only 2.25 cm across that span already costs 10% of this moment at 1665 MHz. A constant differential path rate near **3.14 cm/s** gives its first zero.

Actual windows have gaps at block edges, finite symbol duration and estimates of the mean. This calculation describes a failure mode, not the exact detection probability. The sign of a frequency shift is convention-dependent. The magnitude of the path-rate conversion is λ|f| for the total difference of the two propagation paths. No radial speed of the source is inferred.

Searching over differential frequency, accounting for the shortened coherent interval and testing short symbol periods separately would address this failure. Common motion of the direct and delayed fields can cancel. The stringent bound acts on their **difference**.
