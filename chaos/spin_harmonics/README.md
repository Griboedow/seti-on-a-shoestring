# Can spin phase distinguish a delayed pulse from a split pulse?

**Even two exactly measured harmonic phases can agree for different pulse shapes.** Using the second harmonic's magnitude distinguished two simulated paths from a rigid shift in all eight large-shift trials on each target, but rarely at half that scale. No prescribed phase sequence survived on the actual Her X-1 or Cen X-3 measurements.

![A pulse translated by 36 degrees and two superposed copies centered at the same phase, with the photon-by-photon amplitude test on both targets](phase.png)

## Why the ambiguity matters

Shifting an intensity pulse by δ radians multiplies its Fourier coefficient at harmonic h by exp(ihδ). Splitting the light equally between the original and a copy delayed by twice as much multiplies it by

$$
\tfrac12(1+\exp(2ih\delta))=\exp(ih\delta)\cos(h\delta).
$$

For |δ| < 45° both of the first two cosines are positive. The phases are identical in the two models, even though the split reduces harmonic magnitudes. [Pulse shape changes in Cen X-3](https://arxiv.org/abs/0909.4271) already complicate timing. This [control](split.md) shows why even a correct harmonic phase ratio cannot prove that the entire signal moved.

A 22.5° displacement corresponds to one sixteenth of a spin, about 77 ms in Her X-1 or 299 ms in Cen X-3. If geometric, this would require a change of about 23,000 or 90,000 km in the propagation distance. A real passive path would need additional latency to allow both signs. The simulations shift pulse phases within a given spin. They do not model photon transfer across spin boundaries, period reacquisition or any specific physical actuator.

## Measured phases

We recovered the first two Fourier moments from **9,308,580 photon arrival times** in [seven NICER visits](visits.csv). The [earlier analysis](../xray_pulses/README.md) measured peak attenuation in binned profiles. This test uses unbinned phases from the same clock fits. We predict the second-harmonic sign in one detector group from the fundamental in the other, then swap groups. Each group uses its own phase origin per block. The test uses spin phase of the intensity profile. The electric field was not recorded.

| Later visits | Spins | Sign agreement | Median absolute phase mismatch | Next-sign accuracy |
|---|---:|---:|---:|---:|
| Her X-1 B, C | 3,189 | 51.6–55.2% | 16.4–19.8° | 48.9–51.3% |
| Cen X-3 B, C, D | 2,912 | 57.7–62.2% | 6.6–8.6° | 47.7–52.4% |

Ranges cover all [directions and visits](directions.csv) indicated. None reached 70% sign agreement or the required phase concentration above a seven-spin displacement. Neither target met the [fixed quadratic prediction](protocol.md) at 22.5°.

## Detection and a separate shape check

Applying a rigid shift with a known map at 22.5° passed the one-step test on all three later Cen X-3 visits in 31/32 placements. A stochastic one-step mimic did so in 18/32. Both scored **zero at two steps**. At 45° rigid shifts passed the complete test 18/32 times and a weighted two-path profile also passed 18/32 times, with 17 starts in common. Her X-1 never passed both steps for the rigid map. No shift scale met the 24/32 sensitivity criterion. [All control families](summary.csv)

The weighted model treats an empirical photon distribution as a smooth profile and suppresses noise as well as signal. We therefore [allocated individual photons](photon_test.md) randomly between two paths. The variance about the weighted model averaged 0.999 times the predicted variance. The split's phase detector then passed 0/8 across the later Cen X-3 visits at 45°, compared with 2/8 rigid shifts on those same starts.

A separate receiver compares the average normalized second-harmonic magnitude at large and small apparent fundamental shifts, using different detector groups. A ratio ≤0.90 in both directions predicts a split. The following counts require correct classification in every later visit for that object.

| Known scale | Rigid, Her X-1 | Split, Her X-1 | Rigid, Cen X-3 | Split, Cen X-3 |
|---|---:|---:|---:|---:|
| 22.5° | 8/8 | 0/8 | 8/8 | 1/8 |
| 45° | 8/8 | 8/8 | 8/8 | 8/8 |

The [magnitude test](photon_summary.csv) distinguishes these particular models at a large shift. It does not identify a message. The [unmodified ratios](raw_angles.csv) have no physical path interpretation in the absence of the predicted changes. Accretion, absorption, clock and detector systematics remain alternatives. Replays use the same photons and fixed clock fits.

## Reproduction

The [NICER sample and original file URLs](../xray_pulses/selection.csv) and [instrument caveats](../xray_pulses/details.md) apply. The local [phase lock](plan.json) precedes calculation of the individual moments. The [photon lock](photon_lock.json) was added after the weighted comparison. Run `python verify.py` offline to recompute the [phase trials](trials.csv), [path trials](photon_trials.csv), closure identities and binned shift checks from [unbinned moments](moments.npz) and [path assignments reduced to phasors](paths.npz).

For full reproduction, first cache the seven public cleaned events with `python archive.py A B C D` inside [xray_pulses](../xray_pulses/README.md). Run `python verify.py --raw` here to regenerate the moments, audit all original histograms and reproduce photon labels. The generation scripts in order are `moments.py`, `reader.py`, `photon_test.py` and `figure.py`.
