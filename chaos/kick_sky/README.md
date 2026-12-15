# A weak phase kick with no reference between packets

**An expanding phase helped against passive rotation, but the stated margin failed.** In three measured burst backgrounds, a simpler operation reversing the phase gave the most correct decisions of the eight fixed readers. The actual bursts did not show the predicted two-angle relation. Even inserting the rule into the measurements never made it detectable across all three.

## What changes physically?

Suppose a transmitter can disturb an existing oscillator briefly, then must let it run. Each packet has only four measurements. The receiver knows their timing but has no reliable initial angle or linear phase drift. A single input of ±5.625° precedes the second of three updates. If the measured variable is twice the polarization angle, this is a ±2.8125° position-angle command. Each update multiplies phase by G and adds a constant. For G = 4 a reader can use

`R = 4q₀ − 9q₁ + 6q₂ − q₃ modulo 2π.`

The initial state, offset and linear drift disappear. The two possible responses are ±45°. The same large coefficients amplify readout errors. Using G = −1 instead means reversing the phase at each step. That gives a smaller response but also much smaller noise coefficients. Such a device would need a phase-conjugating operation. Ordinary gain could also mimic the amplified command. [Model and prior predictions](protocol.md)

## Two signs per measured disturbance

The [Nançay records](../bright_grid/README.md) give simultaneous Q+iU in two frequency sets. We applied the simulated oscillator to **the entire measured angle**, including its fluctuations and noise. We counted a sign only if both sets read it correctly. The real source did not receive any commands.

| Later part | Retained four-sample packets | Best passive reader | G = 2 | G = 4 | G = −1 | G = 4 counting missing packets as failures |
|---|---:|---:|---:|---:|---:|---:|
| B1 | 296/299 | 79.6% | 80.7% | 84.1% | 90.0% | 83.3% |
| B2 | 155/272 | 86.1% | 85.5% | 88.1% | 97.4% | 50.2% |
| B3 | 112/295 | 75.4% | 78.1% | 78.6% | 84.8% | 29.8% |

All but the last column of percentages condition on retained packets. The passive baseline gets its best result among five readers and three allowed timings on each burst. Only B1 met both 80% accuracy and a three-point advantage for G = 4. We required two bursts. With one update of timing error the G = 4 readout flips polarity and halves its response. The original decision convention then gave only 1.9–5.8% joint accuracy. Adding state noise of half the kick RMS before each gain reduced G = 4 to 76.1%, 80.1% and 72.1%. [All strengths, timing and noise checks](rates.csv)

## Recognition is harder than reading

No frame offset passed on the [unmodified sky](sky.csv). The ideal reference with 1° phase noise passed in 64/64 placements. With original angular disturbances [the injected pattern](injections.csv) passed in 0/64 across both halves of any one burst. For example, B1 went from 0.545 to 0.308 on the contrast test against a threshold of 0.35. At either injected sign the phase statistic shifts by ±π/4, so cos(4R) simply changes sign. The same unfavorable number recurs on all 64 placements. These are repeated backgrounds, not independent trials of that margin.

A weak output change, rapid timing uncertainty, an unknown control fraction or a missing measurement can defeat this test. The negative result gives no general exclusion of controlled emission.

## Reproduce

Run `python -B verify.py` offline with NumPy. It evolves wrapped states with independent offsets and slopes, checks mask coverage, and reproduces all tables from [the compact polarization sums](../repeat_sky/linear.npz). The [bright-sample audit](../bright_grid/README.md) verifies those sums against the calibrated archive. [Plan](plan.json) · [Code](implementation.json) · [Results](score_lock.json)

Based on D. M. Hewitt et al., [FRB 20220912A](https://arxiv.org/abs/2308.12118), [Zenodo data](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The four-sample contrasts and simulations are our analysis.
