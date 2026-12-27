# The LHS 1817 catalog wave weakens more than random deletions predict

The [2014–24 catalog projection](../remnant/findings.md) at the old W2 peak falls from +0.639% to +0.191% when we reject scans with a bad pixel within two pixels of the star. **Only 14 of 8,192 shifted masks gave at least that large a decrease.** Freely permuting the same labels within visits also gave 14 of 8,192. The timing of the rejected measurements matters. This comparison cannot tell whether the detector biased those measurements.

## Holding the number lost in each visit fixed

We [planned](plan.md) this retrospective check after seeing a larger decrease than in all [39 field controls](../attrition/ranks.csv). We kept each of the [289 scans](../remnant/scans.csv) at its observed time with its measured flux and error. In each visit we moved the two nested rejection labels together, either rotating their sequence in time order or shuffling freely. Rotation preserves runs around a circle, including an artificial last-to-first adjacency. For each mask we refitted the two shared harmonics and visit constants, updating visit means and normalized errors.

| Catalog cut | Scans | Decrease in percentage points | Rotation tail | Shuffle tail |
|---|---:|---:|---:|---:|
| None to 2 pixels, primary | 289 → 129 | +0.4485 | 0.18% | 0.18% |
| None to 1.5 pixels | 289 → 186 | +0.2129 | 4.93% | 4.08% |
| 1.5 to 2 pixels | 186 → 129 | +0.2356 | 0.70% | 1.50% |

The [upper tails](drops.csv) add one to both the exceedance count and the draw count. Both primary tails cleared the planned 5% criterion. The central 95% of random decreases ranged from −0.289 to +0.312 percentage points for rotations and −0.260 to +0.312 for shuffles. The two steps use the same assignments. Their tails are descriptive.

Adding a 0.6% cosine everywhere moved the primary decrease by less than 0.001 percentage points. Adding a 2% cosine only on the rejected scans raised it to 1.484 percentage points, exceeded by zero random assignments under either scheme. This checks sensitivity to a strong signal concentrated on those scans.

## Direct sums on the same dates

The [3.5 pixel extraction](../direct/findings.md) already excludes damaged cores. Of its 148 scans, 127 survive the wider veto. Here we reassign the 21 additional rejections among these 148 scans alone, using the same labels for both measurements and equal scan weights after visit normalization.

| Measurement | Before | After | Rotation tail | Shuffle tail |
|---|---:|---:|---:|---:|
| Direct aperture | +0.471% | +0.416% | 22.2% | 20.7% |
| Catalog on identical scans | +0.327% | +0.223% | 4.52% | 4.30% |

The direct decrease was 0.049 percentage points smaller than the catalog decrease. This paired difference falls inside both central 95% ranges. These data cannot establish that the methods respond differently. They share photons and omit 38 of the original 186 core survivors.

Detector position, phase sampling, repeated exposures, photometric precision and genuine stellar variability can all affect which measurements carry the signal. Real masks need not be exchangeable within a visit. These tails describe the two specified reassignments after the pattern was known. They do not give the probability of an artifact or of a real periodic source.

Run `python measure.py` offline with the [project dependencies](../../requirements.txt). [The script](measure.py) checks every visit's rejection counts, reproduces the earlier catalog coefficients and checks observed and sample reassigned fits using explicit visit intercepts.

[Both targets](../README.md) · [All results](../../RESULTS.md)
