# Can a weak phase command survive a blank reading?

**Yes in a replay, under a specific restriction on the transmitter.** With one small kick and three available measurements, negative phase doubling beat passive rotation by 11–13 percentage points on all three late burst backgrounds. The original measurements showed no such pattern. Doubling the passive command reproduced the same accuracy exactly. The restriction on the command matters.

![Four sampling times and correctness on three measured backgrounds. The third reading has zero coefficient. Three-read negative doubling and four-read phase reversal gave similar scores.](gap.png)

## Why this particular gap?

One [published oscillator model](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=3) gives a phase update x′ = −2x − π/2 in its reduced description (Eq. 9). Our [proposed control](protocol.md) changes the oscillator phase once by ±δ just after the second measurement. Assume the state keeps evolving even if switching or detector recovery prevents the third measurement. A receiver with an unknown angle and linear drift can compute

`R = 2q₀ − 3q₁ + q₃ modulo 2π.`

The unknown starting state, constant drive and drift cancel. The kick changes R by ±4δ. Under passive rotation the best timing gives ±2δ with a suitable sign convention. [The derivation](../kick_reference/negative.md) covers all fixed schedules of rotations and phase conjugations under its noise and nuisance assumptions. The transmitter still needs a stable phase multiplier, pump, timing and a controllable input. We have no measurement of its energy cost or evidence that a natural source supplies it.

## What was measured?

[Nançay](../bright_grid/README.md) measured Q+iU in two frequency sets. We used its angles as disturbances on the hypothesized oscillator, tested both signs on every retained frame and required both readers correct. The kick of 5.625° in that variable corresponds to 2.8125° of polarization angle. A four-slot frame lasts 64 µs. The clock and boundaries are supplied. The third reading was **deliberately withheld**. In these data every retained packet also had a bright third reading, so the data do not establish naturally occurring dropouts.

| Later interval | Retained frames | Passive with one kick | Negative doubling | Reversal with four reads | Negative doubling per scheduled opportunity |
|---|---:|---:|---:|---:|---:|
| B1 | 296/299 | 464/592 (78.4%) | 538/592 (90.9%) | 90.0% | 90.0% |
| B2 | 155/272 | 264/310 (85.2%) | 299/310 (96.5%) | 97.4% | 55.0% |
| B3 | 112/295 | 162/224 (72.3%) | 191/224 (85.3%) | 84.8% | 32.4% |

The two signs on a given frame share the same disturbances. The last column charges for rejected frames as erasures. Two of three intervals reached both predicted thresholds, 90% accuracy and an eight-point advantage. None gained two points over reversal with all four measurements. State noise before the multiplier with RMS equal to the kick reduced the three scores to 71.4%, 73.3% and 69.2%. The same noise after it gave 83.3%, 87.0% and 79.6%.

## What can a search recognize?

On the original records and the displaced backgrounds there was no two-peak relation in the predicted angle. Applying the simulated shifts gave 64/64 joint passes, versus 0/64 with independent signs between frequency sets. An alternating sign unrelated to any message also passed. All sign placements reuse the same contrast because adding ±π/8 to R flips cos(8R) exactly. The narrowest injected contrast was 0.382 against the required 0.35. Neither the repeated successes nor the ordinary imitation identify a chaotic transmitter.

[All counts, controls and thresholds](results.json) · [Plan](plan.json) · [Implementation](implementation.json) · [Output hashes](result_lock.json)

Run `python -B verify.py` offline to recompute the comparisons, remove all third readings with NaN, and check the response against a direct simulation of noisy wrapped states. Run `python -B figure.py` for the plot. The cited model was identified during interpretation, after the [follow-up protocol](protocol.md) and scores. The earlier assessment of the passive edge reader used these same measurements.

Based on D. M. Hewitt et al., [FRB 20220912A](https://arxiv.org/abs/2308.12118), [Zenodo data](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The blanking, model and evaluation are our analysis.
