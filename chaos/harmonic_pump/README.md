# Can a pulsar's third harmonic supply a changing phase reference?

**The measured third harmonic was too weak for this receiver.** All 2,331 four-spin packets had the required photons. None cleared the stronger exposure check on all six third-harmonic readings. No visit passed either the timing relation or the sign test. A simple shift of the pulse on the hidden spin can also give exactly the same response as a simulated kick.

We measured unbinned spin phases on the [seven previously used NICER observations](../xray_pulses/selection.csv). The candidate reference is the third Fourier harmonic of the X-ray intensity profile. Its measured phase supplies a noncausal comparison with the fundamental. No external drive, electric-field phase or triggered excitation was observed.

## What was measurable?

Each arm supplies a signal and a reference from disjoint detectors. The two arms share the pulsar and fitted clock. In a four-spin packet the signal uses slots 0, 1, 3. The reference uses slots 1, 2, 3. We read either the third harmonic or three times the fundamental phase from exactly the same reference photons. The [protocol](protocol.md) fixes the clock, exposure and comparisons.

| Later visits | Packets | Third harmonic strength | Fundamental on same photons | Sign agreement on sky |
|---|---:|---:|---:|---:|
| Her X-1 B, C | 785 | 1.40–1.47 | 2.81–3.06 | 50.4–50.5% |
| Cen X-3 B, C, D | 713 | 2.16–2.35 | 6.53–8.17 | 51.8–58.2% |

Strength is the visit median of the Fourier sum magnitude times $\sqrt{2/N}$ for $N$ photons. The stricter panel required strength ≥3 on every reading. That panel was unavailable in all seven visits. The table uses every complete packet. In the later Cen X-3 visits the mean cosine of the third-harmonic phase difference between groups reached 0.647–0.669. Yet pairing the reference with the correct signal packet improved the weaker arm's mean cosine by at most 0.0094 over a shifted reference, against a 0.10 requirement. [Exposure](exposure.csv) · [Unmodified measurements](sky.csv)

## Would a simulated command survive?

A hypothetical 5.625° input to a negative doubler gives a signed 22.5° response after correcting for the drive. The table counts how often **both** detector arms read the sign correctly. Both possible signs were tried on every packet. The two trials share the same errors.

| Later visits | Third harmonic | Ordinary pulse clock | Exact external reference |
|---|---:|---:|---:|
| Her X-1 | 402/1,570 (25.6%) | 23.6% | 32.9% |
| Cen X-3 | 420/1,426 (29.5%) | 33.1% | 53.3% |

No visit approached the 90% requirement at this input. The first two columns compare preservation of the same imposed contrast with identical photon budgets. The last assumes a perfect drive measurement at no cost. Even this leaves substantial uncertainty in the fundamental. These are conditional sensitivities on old profiles. The [full scores](sensitivity.csv) include both arms separately and a double-size input.

**A rigid shift of only 3.75° on slot 2 gives the same 22.5° response.** The fundamental is hidden at that time, but the reference still sees the shifted pulse. We verified both signs directly on every selected slot-2 reference photon. The [derivation and limitations](details.md) explain why a successful contrast alone would not identify the physics. Poor recovery here gives little power to exclude a signal.

## Reproduce

Run `python -B verify.py` with NumPy to reproduce the tables from the [packet sums](packets.npz) offline. Use `python -B verify.py --raw` with Astropy and the seven cached [NASA HEASARC NICER files](../xray_pulses/selection.csv) to check their hashes, every earlier histogram, all fundamental moments and the photon-level shift. See the [original reduction](../xray_pulses/details.md) for retrieval and instrument caveats. [Input hashes](plan.json) · [Output hashes](outputs.json)
