# LHS 1817 outbursts repeat a detector offset

The eleven optical rises do **not** cluster at the predicted infrared peak. Seven weaker events with measurable positions do repeat a displacement first seen in three strong ones. **It points east on one detector and west on the other.** The measurements suggest a camera response worth checking before assigning outbursts to a different object.

![Outbursts by orbital phase above and effective positions relative to the second cosine below](centers.png)

## Orbital phase

[Two-minute TESS photometry](../../phase/archive.csv) covers the binary in late 2019 and late 2022 to early 2023. The [earlier study](../radio/findings.md) counted outbursts and checked windows around LOFAR observations. The new [test](plan.md) fixed the phase from [2010 W2 and radial velocities](../../epoch/findings.md) before locating outbursts on the orbit.

* We required two adjacent high measurements in **both** simple aperture and corrected photometry, which use the same pixels. The plot shows the smaller rise over both samples and both products. Thresholds were the larger of 1% and five robust scatter scales after removal of a one-hour median. We joined starts less than 30 minutes apart.
* Correcting for recoverable exposure within each two-day block, the mean cosine at the [event times](events.csv) was +0.299 in sector 19 and −0.258 in sector 60. Combined, **+0.046** against a 0.487 cutoff gave an [upper tail](scores.csv) of 0.413 in 100,000 trials. Shifting clusters together in exposure rank gave 0.417. Extreme clock resamples gave 0.373–0.461. At a 2% cut five events remained and the score was negative.
* Before median removal, we added a four-minute plateau with a five-minute decay at every eligible start. We [recovered](cuts.csv) 28,289 of 28,377 at 2% but only 2,187 at 1%. Holding the observed counts fixed, even an event rate proportional to one plus the predicted cosine passed both the significance and sector sign cuts in only 56,339/100,000 trials. A weaker preference could easily be missed.

## Effective positions

One strong rise had a background excursion of 7.3 robust scales. The only two-sample negative excursion preceded it by four minutes under the rolling median. A centered filter can produce a dip before a large event. We [checked](positions_plan.md) the added light of all three events above 5% and then [compared](double_plan.md) them to an internal reference, the light varying twice per orbit.

| TESS sector | Strong outbursts from double wave | Weaker outbursts from double wave | Weaker projection | Perpendicular miss |
|---|---:|---:|---:|---:|
| 19 | 0.153 pixels | 0.177 pixels | 1.135 | 0.033 pixels |
| 60 | 0.249 pixels | 0.229 pixels | 0.909 | 0.032 pixels |

After measuring the strong events we [predicted](weak_plan.md) that the weaker events would project beyond 0.5 in both sectors on a line from the double wave (0) to the mean strong-event position (1). Four and three had full coverage. The [test passed](weak.csv). A pre-event baseline alone gave 1.232 and 1.000. Injecting the same weak signals into quieter data at the strong-event centroid passed in 9,987 and 9,951 of 10,000 sets per sector. At the double-wave position the counts were 14 and 7. This checks noise and the estimator conditional on the reference positions. It does not simulate optics or calibrate sky astrometry.

On the nominal sky transformation, strong offsets were (−2.28″, +2.03″) and (+3.98″, +2.89″) east and north. The fundamental positions also moved, by (−1.08″, +0.63″) and (+1.36″, +1.22″). In detector coordinates all six offsets lie within **12° of the axis with the smaller local plate scale**. This [exploratory observation](axes.csv) came after the position test. The [TESS handbook §7.6](https://archive.stsci.edu/missions/tess/doc/TESS_Instrument_Handbook_v0.1.pdf#page=49) describes a field-dependent, slightly chromatic pixel response. Changes in spectrum, pointing, asymmetric aperture losses and blending can move the apparent center of extra light. No color calibration here converts these displacements to temperatures. Neither detector resolves the binary.

## Checks on other data

In [sector 20](later_axes.csv), observed on a different detector immediately after sector 19, the fundamental and double-wave positions differed by 0.053 pixel. Their displacement fell **2.8°** from the [predicted axis](axis_plan.md) against a 20° cutoff, or 3.3° without pointing decorrelation. Five pooled outbursts lay 0.57° away from that axis. The [phase preference](later_scores.csv) stayed weak (p = 0.493). One event near −0.377 cycles had a minimum rise of just 1.94%, below the [separate 5% requirement](positions_plan.md). The only event above 5% rose at +0.284 cycles. These checks require at least two additional sectors for confirmation.

Could the same neighboring star be flaring in two different apertures? We [inverted](blend_plan.md) the second cosine and pooled outburst positions through each actual mask for 525 achromatic elliptical Gaussian responses. To reproduce the observations a second source must lie **west** of the double wave in sector 19 and **east** in sector 20. Even allowing ±0.03 pixel along each coordinate, the [full grid](blend.csv) gives an eastward separation at most −1.76″ and at least +3.24″ respectively. Increasing quadrature order changed unperturbed bounds by less than 0.001″. Changing the mask alone did not rescue a fixed neighbor in this model. Asymmetric, color-dependent responses or multiple variables remain possible.

[Wavelength sensitivity in Kepler pixels](https://doi.org/10.3847/1538-3881/abd31c) motivates asking whether a cooling outburst's position shifts during decay. The [within-event test](cooling_plan.md) used the three available sectors. Three of four strong outbursts had bright enough tails. All three [shifted back](cooling.csv) along the predicted detector axis, on average 0.049 pixel, but the [conditional tail fraction](cooling_test.csv) of 0.0145 missed 0.01. Only two met the brightness cut with a linear baseline. For a simulated 20% return, just 24,390 of 100,000 sets passed the main statistical and sign cuts. No temperature change is established.

## How to check

We used raw SAP flux times the first moments relative to the nominal target pixel after pointing correction. At an outburst, fit excess moment against excess flux over ten minutes relative to a local linear baseline. [Control positions](positions.csv) include a pre-event baseline, no pointing correction and synthetic additions. A [Gaussian approximation](aperture.csv) to the aperture gives less than 0.10 pixel displacement at the target, but misses the structure of the real response.

For [orbital positions](double.csv), fit moments and flux jointly in time with independent quadratic two-day trends, pointing terms, and both orbital harmonics. Use the ratio of second cosine coefficients. For the fundamental, project both moment coefficients onto the flux coefficients. Twenty thousand block resamples gave 95th percentile position deviations below 0.014 pixel for the second cosine. The two harmonic positions themselves differ by 0.063 and 0.093 pixel. Block scatter does not capture such systematic differences.

Use the [repository environment](../../requirements.txt) here. The two light curves are shared with the radio analysis when cached.

~~~sh
python extract.py --download
python phase.py
python positions.py
python double.py
python weak.py
python axes.py
python figure.py
python extract.py --download --followup --sectors 20
python phase.py --followup
python axes.py --followup
python cooling.py
python blend.py
~~~

Sectors 59 and 73 returned HTTP 503. To run the full three-sector follow-up use `python extract.py --download --followup`, `python phase.py --followup` and `python axes.py --followup`.
