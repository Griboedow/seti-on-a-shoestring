# A second look through the same patch of sky

27 December 2026 · [Original plan](plan.md) · [Moving cloud test](motion.md) · [Calendar](returns.csv) · [Other ideas](../README.md)

**Earth's motion produces 160 predicted returns in 2027–28 for 132 pairs of stars.** The paths cross in the sky planes of 87 nearby stars. We used catalog astrometry only. We have no evidence of a cloud, an eclipse or a structure at any crossing.

[Zeegers et al., §6](https://arxiv.org/pdf/1402.7227#page=14) wanted to measure extinction across a disk. They had good reason to pass over stars that move slowly across the sky. A background star might illuminate the same region again. We wanted exactly that repeat. If material stays fixed relative to the foreground star, the same pencil of light can sample it from two directions as Earth orbits the Sun.

![A 2028 path through a crossing and a close view with two possible positions of an orbiting cloud](loop.png)

For illustration we chose the most nearly perpendicular crossing with 35 days of margin and all 256 perturbations passing. Gaia DR3 **2148295813431269888** shines behind **2148295813432939392**. The first path goes almost due west and the second almost due north. They cross on 13 January and 10 September 2028 in the model. A cloud on the example orbit moves 0.163 au between these dates. The foreground star lies far outside the plot.

## How often does the ray return?

| Stage | Count |
|---|---:|
| Nearby stars in the slow-motion sample | 2,106 |
| Gaia DR3 records in six complete 22″ cone batches, including the centers | 14,002 |
| Nearby stars passing identification and astrometry cuts | 1,511 |
| Pairs with a usable distant source | 1,639 |
| Pairs at 6–20″ and 100–800 au at J2016.0 | 1,052 around 487 stars |
| Qualifying self-crossings with parallax | 160 for 132 pairs |
| Straight paths with parallax removed | 0 |

We projected the relative proper motion onto east and north in the foreground plane. The annual term in au is Earth's projected barycentric position times one minus the background-to-foreground parallax ratio. We solved for two different times with the same **two coordinates**. The [cuts](plan.md) include the angle and solar elongation. The median angle was 59.3° and the median interval was 281.8 days (range 197.5–319.8). The actual crossings are at 178–811 au. The radius cut applies at the catalog epoch.

A daily scan recovered the same solutions as a three-day scan. Propagating the two celestial directions separately with fresh Earth positions put every pair of rays within 0.000085 au. That difference checks numerical approximations only.

In 153 of 160 cases all 256 draws of formal errors retained a nearby solution. The minimum was 221 of 256. The median 90th-percentile shift was 0.38 days for the first visit and 0.35 days for the second. These are sensitivity tests. We drew proper motions and parallaxes independently, retaining signed estimates even for distant sources. We ignored covariance, perspective acceleration, unresolved companions and systematic error. A site still needs local visibility and sufficiently precise photometry.

## Can ordinary orbital motion mimic a repeat?

Place a circle of radius 0.05 au exactly on the ray at the first crossing. A stationary central passage has a median local duration of 5.34 days across the 320 visits. This estimate uses the instantaneous speed. Curvature matters for slow passages.

| Assumed face-on circular orbit | Ray inside at the exact second date | Ray inside at some time within ±30 days |
|---|---:|---:|
| 0.5 solar masses | 0 of 160 | 43 of 160 |
| 0.1 solar masses | 10 of 160 | 101 of 160 |

For the extra exact-date comparison at 0.1 solar masses, the chord is twice the radius times the sine of half the orbital angle, using a period in years of √(radius³/mass) in au and solar units. The 0.5 solar mass example moves 0.092–0.259 au. Six displacements are shorter than a diameter, so an off-center first passage could change the exact-date result. The month-wide test accepts either direction of rotation and includes days outside the calendar and solar visibility cuts. A separate grid spaced by 0.01 days agreed on all 640 direction and mass decisions. Neither mass is a measurement of these stars. Inclination, extended dust, multiple clouds, and chance stellar variability all weaken any inference.

## What would turn this into an observation?

First check each selected pair by ID, coordinates, aliases, known disks, multiplicity, prior photometry and visibility. Establish sensitivity with injected signals. Specify the timing interval, comparison stars and controls for annual observing conditions before measuring a first passage. If the background star fades, freeze the second date and the predicted attenuation at the intersection. The two cuts through a patch can have different profiles. Reserve another telescope and stars on the same detector for validation. A repeat would constrain opacity and motion. It would take separate evidence to infer technology.

## Reproduce the calculation

From the repository root, run the offline checks and redraw the figure.

```sh
python -Werror ideaspace/return/verify.py
python ideaspace/return/plot.py
```

[Verification](verify.py) uses the frozen [GCNS selection](foreground.csv.gz) and [Gaia DR3 fields](field.csv.gz). To rebuild the inputs from [VizieR](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/649/A6/table1c) and [IRSA](https://irsa.ipac.caltech.edu/) use [acquire.py](acquire.py) in a fresh checkout. Compare [query receipts](queries.json) before running [motion.py](motion.py), which calls [geometry.py](geometry.py) and writes the calendar. We used Python 3.12, NumPy 2.4.4, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3 with its built-in ephemeris, Matplotlib 3.11.2 and Requests. Credit to ESA/Gaia, DPAC, the Gaia Collaboration, CDS and NASA/IPAC IRSA.

| Calendar columns | Meaning |
|---|---|
| front, back | Gaia DR3 source IDs. Import as text or 64-bit integers. |
| date1, date2, day1, day2 | Nominal TDB dates and days from 2027-01-01 00:00 TDB |
| angle, elong1, elong2 | Acute crossing angle and two solar elongations in degrees |
| residual, radius, drift | Numerical miss, foreground distance in the sky plane and 0.5 solar mass orbital chord in au |
| duration1, duration2 | Approximate stationary central durations in days |
| stable, miss90, shift1, shift2 | Accepted draws of 256, 90th percentile miss at fixed dates in au, then 90th percentile absolute date shifts among accepted draws in days |
| mid, low with ccw, cw | Minimum misses in au for 0.5 and 0.1 solar masses and both directions with east to the right. The corresponding days columns give offsets from the second date. |
