# Can we read a smaller phase change than we can recognize?

**Yes, on these measured backgrounds.** We added hypothetical rotations to the polarized OH emission recorded at Jodrell Bank and Westerbork. On three later intervals the two receivers read a known ±0.352° input correctly together in **173/192** paired trials. A search for the predicted angular structure failed even with those same changes inserted. The original measurements showed no such pattern at either scale.

![At the smallest command, negative doubling reached 90 percent joint accuracy. The angular concentration after injection was too low at Westerbork to recognize the predicted pattern.](readout.png)

### Two receivers on one maser feature

In [EVN observations of W75N](data.md), both stations measured the relative phase of circular feed components every four seconds. The [first plan](protocol.md) withheld the third of four readings. For an ideal phase update `x′ = −2x+c`, a single kick just before update two changes `2q₀ − 3q₁ + q₃` by four times the kick. Constant phase and linear drift cancel. A persistent passive input at its best time gives half that response. Each 16-second packet was tested with both signs on the **same** measured disturbance.

[In A–C](sensitivity.csv) all three readers reached 192/192 at ±π/32. The predicted five-point gain at ±π/128 failed. A diagnostic sixteen times smaller than the initial input suggested a useful comparison. We [fixed a new forecast](repeat.md) before acquiring D–F, three subsequent 512-second intervals.

| Both stations correct at ±π/512 | D | E | F | [Combined](repeat_sensitivity.csv) |
|---|---:|---:|---:|---:|
| Negative doubling, three reads | 58/64 | 57/64 | 58/64 | **173/192 (90.1%)** |
| Passive, three reads | 43/64 | 42/64 | 48/64 | 133/192 (69.3%) |
| Reversal, four reads | 56/64 | 57/64 | 55/64 | 168/192 (87.5%) |

The 20.8-point gain over passive cleared the 15-point prediction. The 2.6-point gain over reversal missed the five-point prediction. Jodrell Bank was correct in 192/192 trials and Westerbork in 173/192. Both signs worked at both stations on 77/96 packets. With half the polarized component responding, joint accuracy fell to 133/192. Giving passive rotation twice the input matched the negative doubler exactly.

### A signal can be readable and still escape detection

The [native tests](repeat_sky.csv) required the measured residuals to cluster near the two predicted angles at both stations. In the [replays](repeat_injections.csv), the smallest input gave 0/64 passes across D–F. With the larger ±π/32 input, shared signs gave 64/64 and separate signs, a one-packet slip and a change at just one receiver each gave 0/64. A simple alternating timer also passed at that larger scale. The 64 trials reuse the same phase errors and the same angular concentration.

A [handedness audit](data.md#handedness-and-precision) found a convention reversal relative to the interferometer. This repeated in D–F. There is no absolute sky angle or common carrier phase here. All third readings were available and deliberately masked. One pass, a supplied grid and simulated responses cannot establish an oscillator, transmitted information or an energy advantage.

Run `python -B verify.py` offline with NumPy. [Provenance and full replay](data.md#reproduce) include the original byte ranges and the raw omission check.
