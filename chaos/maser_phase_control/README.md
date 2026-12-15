# Can two sides of one maser feature cancel a receiver delay?

**Yes, if the relative phase of the two feeds varies linearly with frequency across the feature.** Comparing the middle with both flanks removes this slope and a common phase offset. A rotation confined to the middle remains measurable. We found no evidence for the tested analog sequence in the 1665 MHz OH emission of W3(OH).

![Fine-frequency polarization coherence, observed and injected phase differences, and conditional recovery as the rotated contribution shrinks](curvature.png)

Two disjoint sets of frequencies sampled the same feature. We calibrated on the first 1.07 s, fitted the timing on the remainder of that stretch and tested it twice more. With 179 ms averaging, the two sets agreed on the sign of the relative phase in **30/62 and 29/63** later cells. With 11 ms averaging before combining, they agreed in 33/62 and 33/62. The predicted next signs were effectively constant at the specified 45° scale. These are new measurements of the [same recorded voltages](../polarization_angle/README.md).

In a replay with a known nonlinear rule and unknown clock origin, the receivers recovered the exact timing and the rule in **64/64 and 63/64** trials. With only half of the central polarized cross product participating, both recovered the clock every time and the rule **zero times**. A switch in the electronics confined to those frequencies produces the same result as a source rotation.

Fast cancellation also helped under deliberately severe gain and phase changes, provided the line had already been identified. Under that stress the original long-time coherence requirement would reject every injected example before the receiver ran.

[Observation plan](protocol.md) · [Measured scores](scores.csv) · [Replays](sensitivity.csv) · [Methods and limitations](methods.md)

Run `python verify.py` offline to check the data decisions and sample replays.
