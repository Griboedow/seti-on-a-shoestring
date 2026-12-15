# Can a change of phase zero flip a decision?

**Seven bits per angle preserved the sign of a sum on 191 of 196 new giant pulses for every allowed phase origin. Eight bits preserved the opposite-rotation decision on 190 of 196.** The original four-bit prediction for the sum failed. These counts describe the stability of a calculation, regardless of whether that calculation can read a transmission.

![Retention of decisions on two dates as the number of bits for each projection angle increases, for separate and shared phase origins](precision.png)

## Why a phase convention matters

Each [pulsar observation](../hand_reference/README.md) contains sixteen pairs of filtered complex outputs, one prompt and one delayed, across two polarizations and eight frequencies. Rotating both outputs of a pair by the same angle leaves their complex product unchanged. Rounding them separately before multiplying breaks that symmetry.

At a fixed orientation three bits per phase kept the mean accuracy close to its continuous value. Seven and nine individual decisions changed on the two held-out dates, with some changes helping and others hurting. Here we ask a more stringent question. If a pair's zero point is unknown, which results are certain to agree with the continuous calculation? We kept the measured magnitudes at full precision. This is a cost for angle storage only. A receiver which already knows what to combine can store a product or a decision directly.

## Preselected threshold

In [development](development.csv) we chose the first precision preserving at least 95% of decisions on **each** date. The [choices](choice_lock.json) were frozen before scoring the two further 98-pulse sets. In the severe case each pair can have its own origin. In the shared case all sixteen origins rotate together.

| Decision | Bits | Separate origins, MJD 58245 / 58298 | One origin, MJD 58245 / 58298 |
|---|---:|---:|---:|
| Sum | 4 | 71 / 66 | 86 / 84 |
| Sum | **7** | **96 / 95** | 98 / 97 |
| Opposite rotations | 4 | 44 / 38 | 71 / 58 |
| Opposite rotations | **8** | **95 / 95** | 98 / 97 |

The [confirmation](confirmation.csv) passed for both [selected widths](decision.csv). Six bits also preserved 94/98 on each new sample for the sum, but missed 95% on both development dates. Seven is the first passing width in development, with no universal minimum implied. At the selected widths the earlier comparison window preserved 95/98 and 89/98 for the sum and 95/98 and 97/98 for opposite rotations. Even a noise-dominated decision can be highly reproducible.

## Two independent computations

For any pair, changing the phase origin can round the difference up or down by one sector. Independent choices give at most 65,536 endpoint combinations per event and precision. A sum of real terms is bounded directly. For the other score, each hand sums eight independently chosen phasors. The [CPU calculation](limits.py) builds the polygon bounding those sums and compares at most 16 × 16 vertices. The [GPU calculation](exhaustive.cl) checks all 256 × 256 combinations. Both extrema agreed to absolute tolerance 2 × 10⁻¹³ and every sign classification matched.

On a GeForce GTX 1080 with OpenCL we checked **3,929,014,272** combinations across 2,498 pulses, twelve precisions and both time windows, in addition to synthetic checks. For one shared angle we also evaluated all intervals between the 32 phase crossings. The [protocol](protocol.md) gives the geometric argument and numerical checks.

Run `python verify.py` for a CPU-only audit of all measurements and small exhaustive examples. With PyOpenCL and an OpenCL device supporting binary64 and 256 threads per group, `python verify.py --gpu` repeats the full enumeration. Run `python figure.py` for the plot. The [input measurements](../hand_reference/acquisition.md) are derived from Nikhil Mahajan, [Arecibo B1937+21 data](https://doi.org/10.5281/zenodo.7901384), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
