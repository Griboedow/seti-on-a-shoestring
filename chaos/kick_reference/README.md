# One phase kick, four readings

**Expansion can help when a transmitter can move its internal phase only once and the receiver lacks a phase and frequency reference.** One timing pattern is especially useful. With a phase multiplier of −2, the third of four equally spaced readings can disappear without changing the decision. The state must keep evolving during the gap.

This is a theory and simulation result. Each packet carries one fair bit through a single ±5.625° displacement before a phase update. The receiver gets four instantaneous angles with independent 2.8125° rms Gaussian errors, an unknown starting phase and arbitrary linear phase drift. No pilot or reset is available. The comparison charges for the input displacement and observations. It leaves out the power and hardware cost of changing the phase dynamics.

| Phase operation per interval | All four readings | Third reading missing |
|---|---:|---:|
| Passive rotation, middle kick | 81.45% | 70.35% |
| Passive rotation, best timing | 86.33% | 85.75% |
| Two doublings, middle kick | 91.65% | 50.00% |
| Conjugation, middle kick | 97.72% | 50.00% |
| Negative doubling, middle kick | **98.37%** | **98.37%** |

The table gives correct-decision probability. The passive four-read upper and achievable lower bounds agree at this precision. A regular conjugator beats positive expansion. Moving noise upstream can also reverse the advantage. At four times the readout noise SD before each update, two doublings give 56.02% against 64.86% for passive rotation.

* [Initial plan](protocol.md), [proof and assumptions](theory.md), [Gaussian comparisons](benchmark.csv)
* [Follow-up plan](followup.md) and [negative doubling with all eight fixed rotation and conjugation schedules](negative.md)

Run `python verify.py` here with Python 3.10+ and NumPy. It checks the local plan digests, exact schedule projections, bounded-error examples and two evaluations of the wrapped Gaussian probabilities. For the initial comparison, direct simulations of 100,000 packets per setting agreed within 0.31 percentage points. The [first benchmark](benchmark.py) and [schedule enumeration](negative.py) can also run separately with Python alone. No downloads or observations are used.
