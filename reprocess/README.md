# CSI 2264 | Optical dips and infrared brightening

**No recurring two-band rise passed the test.** Among 56 local optical dips in 17 young stars, the infrared flux fell in both bands in 49 cases after field correction. Only two dips accompanied a rise of at least 2% at both 3.6 and 4.5 μm before and after that correction. They occurred on different stars. The search had limited sensitivity to extra emission superimposed on real infrared fading.

![Local optical and infrared behavior of the two single events, the full sample and recovery of injected signals](response.png)

The [protocol](protocol.md) was locked in commit 390344f before retrieving the photometric values. The [early nomination](nomination.csv) was empty and locked in fbefbcd before the second half was retrieved. The reserve therefore supplies sensitivity estimates and descriptive checks only. The original CSI 2264 papers studied these publicly available light curves years ago. This split checks our particular decision rule within a single campaign.

## Measurement

For each compact optical dip we compared the central infrared flux with local shoulders about half a day earlier and later. We required an absolute rise in both observed bands, preserved after correction by the median of at least five nearby-in-time comparison stars. For this test each object needed two qualifying events in each half, a median across events of at least 2% in the weakest of the four measurements, and an empirical shift rank of at most 5% in the reserve. Exposure pairs are reused across trial centers but never across accepted events for the same object. The plotted infrared points use their individual timestamps. Core membership uses their pair midpoint.

| Dipper sample | Early | Reserve |
|---|---:|---:|
| Eligible stars | 22 | 22 |
| Paired infrared measurements | 2,604 | 3,238 |
| Trial centers with optical and field coverage | 1,553 | 2,359 |
| Stars with at least one selected dip | 11 | 17 |
| Stars with at least two selected dips | 5 | 9 |
| Non-overlapping dips | 19 | 37 |
| Both bands fainter after field correction | 18 | 31 |
| Both bands brighter after field correction, any amplitude | 1 | 2 |
| Events passing the 2% criterion | 1 | 1 |
| Stars passing recurrence | 0 | 0 |

Across all 56 events the median optical depth was 15.1%. The median field-corrected changes were −3.89% at 3.6 μm and −2.44% at 4.5 μm. Of 37 comparison systems only two (both QPS) produced any optical triggers, seven events in all. None passed the two-band 2% requirement. These few events cannot calibrate a precise false-alarm rate. Median absolute field contrasts in the dipper events were 0.23–0.40% across bands and halves. Field correction cannot remove every position-dependent effect.

### Two isolated cases

* **Mon-619**, HMJD 55904.744090. A dip of 8.76% accompanied a raw increase of 5.61% and 4.86%, or 5.44% and 4.62% after comparison with ten stars. One pair landed in the predefined core. Earlier neighboring measurements were also elevated. Its other early dip had corrected changes of −3.33% and −1.65%, and the reserve dip had −3.80% and −2.41%. The archive flags binarity. [McGinnis et al. (2015), Table 1 and §3.4](https://arxiv.org/pdf/1502.07692#page=6) estimated a disk-to-stellar flux ratio of 11.5 at 4.5 μm and reported little correspondence between optical and infrared structure. With that estimated dilution, a 4.62% rise in total flux would take only a 5.0% rise in disk flux if the star were constant in the infrared. [Guarcello et al. (2017)](https://arxiv.org/pdf/1701.04842#page=11) independently discuss its irregular accretion and obscuration.
* **Mon-1144**, HMJD 55922.295285. A dip of 22.68% accompanied a raw increase of 7.05% and 6.95% from three core pairs. Corrected changes were 6.41% and 7.26% with five field references. Its other three dips had corrected changes of (−11.28%, −6.50%), (−9.43%, −6.60%) and (−2.60%, −2.14%). The reserve score was only 1.65%, with 21 of 86 allowed rotations as high. [McGinnis et al., §3.2 and §3.4](https://arxiv.org/pdf/1502.07692#page=9) found unusually strong veiling changes and ultraviolet excess for this object in their sample, as well as intermittent differences between infrared and optical behavior. Its estimated disk-to-star ratio at 4.5 μm was 3.75. The [separate spectroscopic plan](spectral_plan.md) examines accretion during the dip. This cannot change the empty nomination.

The statistic suppresses slow trends. In particular, McGinnis et al. already reported broad optical–infrared anticorrelation in Mon-250 and proposed emission from a disk warp illuminated by an opposite hot spot ([Fig. 12](https://arxiv.org/pdf/1502.07692#page=13)). As an illustration, a sinusoid with a 5% semiamplitude and their 8.93-day optical period would rise only 0.32% at its maximum relative to samples ±0.52 day away. Our result does not contradict multi-day behavior.

## How much could we miss?

Each injection added the same fractional Gaussian pulse to each infrared band at every accepted optical dip of one star. Its FWHM was 4.8 hours. We evaluated each band's actual timestamps, retained the observed background including fading, and recomputed the baselines and shift comparison. Only Mon-297, Mon-379, Mon-660 and Mon-1144 had two or more optical events in **both** halves.

| Added peak | Early recurrence, out of 5 | Reserve recurrence, out of 9 | Reserve with shift rank, out of 9 | Both stages, out of 4 |
|---|---:|---:|---:|---:|
| 1% | 0 | 0 | 0 | 0 |
| 3% | 0 | 0 | 0 | 0 |
| 5% | 0 | 1 | 1 | 0 |
| 10% | 3 | 6 | 5 | 1 |

The last column is recovery for injections one object at a time, since no other real source qualified early. Only Mon-379 passed both stages at 10%. If all systems received such a pulse simultaneously, early ranking would select Mon-619, which lacks a second reserve event. Even this population-wide artificial signal would yield no confirmation under the one-nominee rule. These are deterministic recovery counts in the observed series. They do not set a population occurrence limit.

A compact, passive, grey occulting sheet should still cause net infrared fading under the [illustrative assumptions](protocol.md). A larger illuminated disk surface, differing dust opacities, warm dust variability or accretion can produce a temporary increase. A single positive contrast cannot establish a source of power, and a negative contrast cannot exclude a smaller thermal signal beneath attenuation.

## Reproduction and data

Run from this directory with Python, NumPy, pandas, requests, SciPy and Matplotlib. The first two commands regenerate timing and geometry only. To reproduce the two distinct photometry queries and offline audits, use the commands in order.

~~~sh
python schedule.py
python geometry.py
python test_measure.py
python measure.py early
python measure.py reserve
python report.py
~~~

The [IRSA archive](https://irsa.ipac.caltech.edu/data/SPITZER/CSI2264/index.html) provides the data. Source links, quality flags and exact timing rules are in [protocol.md](protocol.md). The first photometry run must precede the reserve run. The separate output files retain source IDs, event times, raw and comparison contrasts, leave-one-event-out scores and injections. All contrasts are fractional flux except where explicitly labeled as percentages. [counts.csv](counts.csv) and [sensitivity.csv](sensitivity.csv) summarize the two halves. The report recalculates all 56 dipper event contrasts from direct time masks and checks their agreement to 10⁻¹⁰ in fractional flux. The synthetic checks verify timing, disjoint pairing, sign and field vetoes, rotation ranks and recovery.

## Spectroscopic follow-up

A [separate check of Mon-1144 with 21 VLT/GIRAFFE spectra](spectra.md) finds strong blue Hα emission during the optical dip. The summed wings rank fourth of 18 usable dates. The result falls short of the preselected criterion and cannot establish a causal link to the infrared rise.
