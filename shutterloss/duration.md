# Can the two TESS sums tell a two-second blackout from a longer dip?

**Often, but the start time matters.** A four-second event at half depth removes the same total light as a two-second blackout. In the primary model 3,645 of 131,072 such long events passed the short-event filter. Every one crossed the boundary between two 20 s groups inside a single 120 s bin. A stricter rule based on the adjacent group rejected this particular impostor on fresh draws.

![Probability of passing by duration, then the effect of a stricter neighbor requirement at equal light loss](boundary.png)

## Why the ambiguity exists

The fast sum keeps all ten reads. For the slow measurement the camera removes the highest and lowest reads **for each pixel in each group of ten**. A short deep dip can disappear in the slow sum and be obvious in the fast measurement. If the event straddles the boundary, two low reads can disappear. Both losses can contribute to one large difference between the two products. [Instrument and model](response_plan.md)

We tested nine scenes, with 23 signals or controls per scene, for **27,131,904 placements** in the [initial run](response.csv). With a 20,000 electron/s isolated star and pointing scatter of 0.005 pixel, a complete two-second event passed 67,010 times out of 131,072. Of 65,536 pairs with random phases, 16,667 passed twice with compatible depths. For a four-second half-depth event the corresponding counts were 3,645 and 55. None of the nine no-dip controls passed. This is a simplified simulation of photoelectron statistics, clipping, pointing, sky and read noise on a nine-pixel aperture.

Even in noiseless data, a two-second pulse entirely within one group passes the relative clipping cut at only 56% of read phases. For the longer rectangular impostor split across two groups, the noiseless model requires the smaller piece to contain at least 16.9% of the larger one. That is why the earlier allowance of 35% permits mistakes.

## A sharper rule on new draws

We [specified](boundary_plan.md) a 10% limit for the neighboring deficit after finding this failure. This does not change any decisions in the archived survey. The [new simulation](boundary.csv) used 7,864,320 placements including coherent pointing oscillations. These are paired comparisons on the same simulated photons for the two filters. All four entries below remove the equivalent of two seconds of starlight.

| Primary scene, 131,072 draws each | Original | Stricter | Fraction retained |
|---|---:|---:|---:|
| 2 s complete | 67,114 | 62,698 | 93.4% |
| 3 s at two-thirds depth | 7,301 | 893 | 12.2% |
| 4 s at half depth | 3,619 | 0 | 0% |
| 4 s with one-second ramps | 7,467 | 780 | 10.4% |

Both predictions passed for the specified rectangles. With sinusoidal pointing at 8 or 28 s, 92.9–93.6% of the two-second successes survived and all four-second rectangles failed the stricter cut. At just 1,000 electrons/s it retained only 67.3% of the successful two-second events. At 200 electrons/s neither filter found any in that case. Ramps matter even at the same duration. At two seconds and 1.5 s of integrated loss, 78,151 sloped pulses and 60,517 rectangles passed the stricter cut in the primary scene.

These results concern individual isolated events. Dead time, true aperture masks, saturation, variable backgrounds, centroid cuts, pixel-dependent colors, ground reduction and quality selection can change them. A duration is not identified uniquely. A compact occulter would need both a credible crossing speed and adequate projected size before invoking this mechanism.

## Reproduction

In the [project environment](../requirements.txt) run `python response.py`, `python boundary.py`, `python verify_response.py` and `python figure.py`. The two simulations cache completed scenes in `scratch/`. The verifier independently sorts the raw read values, integrates the pulses and checks both analytic limits and table partitions.
