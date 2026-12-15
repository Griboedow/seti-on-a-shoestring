# Can earlier pulses teach a receiver a turning reference?

**Yes, on this recording of Vela.** The position angle swept through 72–82° in under 3 ms. A template learned from 16 rotations predicted the changing direction in two separate later groups. Both the template and a receiver following each pulse from its own past recovered 24/24 simulated two-sector patterns. A single fixed direction recovered 0/24. **The unmodified pulsar passed none of the three tests.**

![The measured position-angle curves in two later groups closely follow training. The two-step projection rises from 0.03 and 0.04 with a static direction to 0.47 and 0.43 with a longitude template.](swing.png)

## What repeated on the sky

We used [Parkes P1009](https://doi.org/10.25919/5cd2a7f6e410f) on 8 April 2019, a different epoch from the [earlier peak study](../isolated_peaks/README.md). Two interleaved sets of 29 channels near 2304 MHz supplied simultaneous measurements of Q+iU every 16 µs. They share the telescope and source. These are **relative instrumental polarization angles**. The first switched reference failed. A [separately specified later reference](diode_check.md) passed before we opened the pulsar polarization.

| Later rotations | [Position-angle span](span.csv), even / odd | Mean cosine against training, even / odd | [Eligible triples](exposure.json) | Effective triples |
|---|---:|---:|---:|---:|
| A, 48–79 | 81.4° / 81.7° | 0.9990 / 0.9989 | 948 in 31 pulses | 675.5 |
| B, 112–143 | 74.3° / 72.3° | 0.9992 / 0.9982 | 624 in 24 pulses | 439.5 |

The cosine compares the phase of Q+iU, twice the position angle. The curves use nine-cell averages across rotations. The receiver works on **individual pulses**, with gaps retained. No pair or triple crosses a pulse boundary. All three estimators use the same test positions. The two transfers share training and hardware in one short observation.

## What the receiver distinguished

For the proposed two-sector rule, squaring a unit phasor removes a binary sign. Particular products of neighboring squared phasors then predict one- and two-step phase relations. The [longitude model](protocol.md) learns these products separately at each rotational phase from rotations 5–20. The [causal tracker](../sector_track/README.md) instead estimates a local slope from earlier angles within each pulse. The static control uses one mean from training.

| [Model](replay.csv) | Two-step projection A / B | Both sets read the simulated change correctly A / B | [Recovered in both groups](decisions.csv) |
|---|---:|---:|---:|
| Static | 0.028 / 0.040 | 84.1% / 83.3% | 0/24 |
| Local slope | 0.360 / 0.290 | 89.0% / 88.0% | 24/24 |
| Longitude | 0.469 / 0.429 | 90.8% / 90.4% | 24/24 |

The accuracy is the median weighted fraction on retained adjacent pairs. Counting missing pairs as losses across each full 7.168 ms window gives just **6.6% / 4.5%** for longitude. The earlier template improves the two-step projection even though both moving methods reach the ceiling in accepted placements.

Rotating the whole measured polarization by an exact code leaves the true-order product projections unchanged. The [unmodified record](tracks.csv) passed those projections with either moving method. It failed the required diversity and agreement. With longitude the strongest residual harmonic was 0.947 / 0.942 against a maximum of 0.25, and the sets agreed on only 57.2% / 56.9% of changes. Removing the relative cable-phase correction reduced the longitude two-step projections to 0.129 / 0.119, below 0.18. Neither relaxing the endpoint cut nor rejecting every endpoint produced a native pass.

## Limits

* Unrelated labels, independent fractional phases, a single sector, centered PSK, alternating labels and a smooth rotation gave 0/24 each on both moving estimators. Blank and reversed records had enough exposure for their checks.
* **A six-cell cycle with fresh labels passed 24/24 on the causal tracker.** It also passed the forward longitude test 24/24, but all 24 passed in reverse and were vetoed there. A deterministic cycle can imitate the proposed dynamics.
* Rotating only one of two equal contributions gave 0/24 on every method. At rotation θ the resultant amplitude fraction is |cos(θ/2)|, averaging 2/π for uniform angles. We kept the original mask. This is a geometric mixture, without a separation of actual emission components.

The 24 placements reuse one observation, including its noise. Timing and order are supplied. Natural orthogonal polarization modes can flip a sign. Recovery of a known insertion cannot establish chaos or a transmitted message. See [measurements and reproduction](data.md). Run `python -B verify.py` offline with NumPy.
