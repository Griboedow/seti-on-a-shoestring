# TESS predicts the apparent location of flare light

The [LHS 1817 camera effect](../flares/findings.md#checks-on-other-data) repeats on three unrelated stars. Across **12 of 12 qualifying visits** the displacement of the added light points in the predicted direction within **12.41°**, beating a 30° tolerance. A flare can appear several arcseconds from its star on TESS without a resolved second source.

![Signed direction from the image geometry and observed positions of added flare light](angles.png)

## Prediction

The aperture header gives a linear transformation J from detector pixels to angle on the sky. The eigenvector of JᵀJ with the smaller eigenvalue points along the smaller local plate scale. Taking the end with **positive detector row** fixes the sign. We chose that sign on LHS 1817, then [fixed the test](plan.md) before measuring signed offsets in these fields. Angles increase from positive column toward positive row. The shaded band is the tolerance.

For each [outburst](events.csv) fit the excess first moments against excess flux over ten minutes relative to a linear baseline on both sides. Subtract the local mean-light centroid at onset. Pool the vectors with weights proportional to squared excess flux. We used aperture and corrected photometry to select events and the simple aperture for positions.

| Star | Eligible visits | Outbursts | Largest error |
|---|---:|---:|---:|
| Proxima Centauri | 4 | 13 | 7.7° |
| SCR J0740−4257 | 2 | 18 | 12.4° |
| AP Col | 6 | 100 | 9.2° |

The median displacement was **0.257 pixel**. The four [other visits](visits.csv) had a plate scale ratio below 1.01, where the orientation can be unstable. Their errors were 41.4°, 4.1°, 5.7° and 3.9°. In sector 65 the 20 s and 120 s headers even give nearly perpendicular directions. In eligible sectors those directions differ by at most 2.3°.

## Checks and limitations

* Summing the cosines of errors gives 11.922 out of 12. Of [34,560 permutations](scores.csv) of the predicted vectors within each star, only the true assignment reached this sum. The test assumes visits can be relabeled within each star. Camera geometry, masks, crowding and noise change together. This rank describes agreement with a detector prediction. It is not a probability that the causal mechanism is known.
* One event carried 96% of the weight in sector 98. Leaving out the highest-weight event in **every** sector retained 11 of 11 directions with at least one event left. The rank was 3 in 8,640. Quality-zero selection alone and omitting the pointing correction each retained all 12.
* With all 30 short measurements present at allowed quality, 40 events remained on two stars, Proxima Centauri and AP Col. All eight measurable 20-second directions passed. Data gaps and short-cadence flags, including bits with values 64 and 1024, limited this comparison. Both cadences use the same photons.
* Injected profiles centered on the local mean light cleared the angle criterion in 1,875/12,000 trials. At 0.15 pixel in the forecast direction they cleared it in 11,994/12,000. These simulations resample excess profiles on real quieter data. They condition on successful flare discovery and do not simulate optics.
* These [known active fields](../../echoes/targets.csv) are relatively uncrowded. Unlike LHS 1817, we take a reference from the quiescent light in the aperture. Blending can bias that reference. A field-dependent response to bluer flare light is plausible given [the instrument handbook §7.6](https://archive.stsci.edu/missions/tess/doc/TESS_Instrument_Handbook_v0.1.pdf#page=49). Flux-dependent response and aperture losses also merit testing. We cannot infer a flare temperature from this directional agreement.

## At equal brightness

A response to instantaneous count rate could also move centroids. We [matched](loop_plan.md) a rising and a falling 20 s measurement at similar excess in each flare, including windows with incomplete short-cadence coverage. If color changes during the flare, the position could shift back as it cools even at the same brightness. This prediction failed. Of [57 pairs](pairs.csv) within 0.05 in natural log fractional excess, 30 shifted back. The median shift along the predicted direction was **0.0033 pixel**. The one-sided sign test gave p = 0.396 and reversing all signs together by visit gave 0.403. Only five of ten visit medians and one of three stellar medians were positive. AP Col supplies 48 of the 57 pairs.

The [results](pair_stats.csv) vary with pointing correction. Without it the median reaches 0.109 pixel, still with a sign-test p of 0.145. Restricting the difference to 0.03 in log excess gives 23 of 47 positive shifts. Replaying the selection with [synthetic signals](pair_power.csv) in quieter windows passed 7/1,000 times at a fixed offset and 498/1,000 with a 0.05 pixel return. Subpeaks, missing reads and same-band photometry limit this check. It cannot distinguish thermal evolution from changes in flux response.

## Reproduce

Run the following here using the [project environment](../../requirements.txt). The [archive script](../../quality512/fetch.py) verifies the two manifest pairs and caches them under the quality study. The position and scoring scripts read the same paired light curves independently of its flare selection.

~~~sh
python ../../quality512/fetch.py
python measure.py
python score.py
python loop.py
python figure.py
~~~
