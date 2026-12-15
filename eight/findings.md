# A faint carrier search at HD 219134

**None of twelve preselected frequencies passed the later four sessions.** The strongest lead followed the motion of the star and had higher power on target than off target in seven of eight sessions. An extra observation outside the original sample put it in the bottom 4% of the frequency grid. There is no convincing evidence of a transmitter.

![Hydrogen before and after the correction, the held-out ranks, and the extra pointing](recovery.png)

## Did we move the spectrum in the right direction?

HD 219134, also called HIP 114622, was the most frequently observed target in our earlier 692-star Green Bank sample. It has a useful calibration signal along the same sightline. The neighbourhood of the [21 cm line of neutral hydrogen](https://www.cv.nrao.edu/~sransom/web/Ch7.html) contains a strong, broad emission profile. We measured its maximum in each of 24 target observations without using the candidate frequencies.

Before correcting the observer's motion the [peak positions](broad.csv) span **146.49 kHz**. After the correction they span **0.34 kHz**. This checks the sign and coarse scale of the velocity calculation on real telescope data. It does not establish accuracy at one 2.79 Hz channel. Each position comes from a median over time, 256-channel binning, smoothing with a 4 kHz Gaussian standard deviation and a local parabolic peak fit. The plotted [profiles](broad_profiles.csv) average three target observations per date. This is a foreground signal.

## What was predicted?

The [design](protocol.md) works with the original total power **before requiring a detection in any single visit**. We used eight sessions over 182 days, each with three target scans alternating with three observations of other stars. We read about 1.8 MHz in each [archive file](archive.csv) and preserved all 768 time integrations. Every motion model covered the full 200 kHz reference interval. The 142,857 grid positions are correlated.

The [four velocity models](../velocities/findings.md) represent a clock moving with the system barycentre, the stellar reflex motion and the bulk motions of planets b and c. The Earth correction uses the target direction even in comparison scans. A fitted reference frequency absorbs the unknown constant systemic shift. It is neither the received frequency at a particular instant nor a precise source rest frequency.

We matched each integration to a narrow line convolved with its expected frequency sweep. Within each date we separately standardized target and comparison strengths, then standardized the difference. Scan and date contributions were clipped before combining. We selected the three best separated contrast peaks per model in the first four sessions. The [twelve coordinates](https://github.com/Griboedow/seti-on-a-shoestring/commit/ca4026e) were public before the [second half](late.csv) was scored. A few late files had already arrived in the download cache. The scoring program checks the earlier choices and input hashes.

| Motion | Best early coordinate (MHz) | Later target upper fraction | Later contrast upper fraction | Positive later dates |
|---|---:|---:|---:|---:|
| System | 1420.5481076 | 0.0479 | 0.2002 | 3/4 |
| Star | 1420.5039964 | 0.0274 | 0.0069 | 3/4 |
| Planet b | 1420.4954298 | 0.4627 | 0.1529 | 3/4 |
| Planet c | 1420.4826856 | 0.3691 | 0.6718 | 1/4 |

The table shows only the **first-ranked early peak per model**. We used all twelve in the test. Both upper fractions must be at most 0.05/12, with positive contrast in at least three later sessions and no strong combined comparison signal. The smallest adjusted result was **0.329**. As an exploratory check, we slid all twelve coordinates together around the late grid, preserving their relative positions and taking the best joint rank at each shift. [15,610 of 142,857 shifts](shifted.json) did as well or better. This assumes approximate translation invariance and is separate from the primary test.

## Why the best stellar peak did not convince us

The contrast at 1420.5039964 MHz was partly a deficit in the comparison observations. Its early target score was +2.50 while the comparison score was −3.77. Later the scores were +1.90 and −1.55. They are standardized filter outputs, without a Gaussian interpretation. Follow the individual [early](early_sessions.csv) and [late](late_sessions.csv) sessions or all [early](early_scans.csv) and [late](late_scans.csv) scans. A [threefold wider filter](widths.csv) puts the late target upper fraction at 0.147. With a 15-channel Gaussian standard deviation it is 0.243. Neither check supplies affirmative evidence.

The hit sample missed a longer [observation on 2016 June 1](ninth_archive.csv), about 82 days before the first of the eight sessions. We published [one fixed prediction](https://github.com/Griboedow/seti-on-a-shoestring/commit/e66b1b9) before reading that observation's spectrum. At the predicted frequency the target scored **−1.77**, below every one of the six preceding comparison scans. Both portions of the target observation, 16 and 15 integrations long, were negative. The strongest nearby channel lay 337.4 Hz away and received no credit. See the [scores](ninth_scores.csv), [integration responses](ninth_rows.csv) and [local profiles](ninth_profiles.csv). A single additional scan could easily miss a weak source.

## What this search could miss

One 18.25-second integration can spread a narrow line through 251 Hz for b and 116 Hz for c. More importantly, errors in the orbit can move the line by thousands of Hz between sessions. In the [independent template calculation](../velocities/findings.md), a single assumed trajectory retained a median 24% and 5% of the ideal smeared-line signal-to-noise ratio for b and c across all eight sessions. Those estimates use rectangular profiles and white noise.

We tested this loss directly by [inserting artificial lines](inject.py) into the original 18-second spectra, then repeating both selection and validation. Each cell below gives recoveries out of 32 trials. Power is the line's integrated area in units of local single-channel noise, before spreading it over the integration.

| Injected motion | Power 1 | Power 2 | Power 4 | Power 8 | Power 16 | Power 32 |
|---|---:|---:|---:|---:|---:|---:|
| System, exact | 32 | 32 | 31 | 32 | 32 | 32 |
| System, three times wider | 4 | 31 | 32 | 32 | 32 | 32 |
| Star, exact | 31 | 32 | 32 | 32 | 32 | 32 |
| Star, uncertain | 26 | 32 | 31 | 31 | 31 | 32 |
| Planet b, exact | 0 | 1 | 27 | 32 | 32 | 31 |
| Planet b, uncertain | 0 | 0 | 0 | 0 | 1 | 0 |
| Planet c, exact | 0 | 17 | 31 | 32 | 32 | 32 |
| Planet c, uncertain | 0 | 0 | 0 | 0 | 0 | 0 |

**The negative result carries very little weight for either planet.** With orbital uncertainty, only one of 512 nonzero planet injections passed. The stellar trajectory was much easier to recover. The [full table](sensitivity.csv) includes weaker signals and zero-power controls. No zero-power control passed. All [2,304 trials](injections.csv) use the same underlying spectra.

The uncertain case uses 288 draws of the [orbital solution](../velocities/model.py), keeping each draw coherent across dates. Even here b is assumed circular. We gave the filter a favorable frequency offset calculated from the injected early trajectory. We omitted injected power that moved over 3,400 Hz from its assigned position so it could not be counted as another line in the same batch. This tests local recovery with the original single trajectory. We counted a detection only if an early peak in the association window beat the third unmodified discovery peak and also met the later cuts against the original grid. These are conditional recovery rates. A broader orbital search could recover lines that this test missed.

## Reproduction

From this directory run `python collect.py`, `python download.py`, `python stack.py`, `python experiment.py`, then `python experiment.py --late`. Run `python checks.py`, `python ninth.py` and `python figure.py` for the diagnostic plots and earlier epoch, then `python inject.py` for sensitivity. The [archive manifest](manifest.csv) includes SHA-256 hashes of the extracted power arrays. The additional epoch uses the same reduction with its actual 17.986 s time samples and 2.836 Hz channel width. Rebuilding the observations requires several GB of data. No telescope raw files are stored in Git.

The [Breakthrough Listen open data archive](https://seti.berkeley.edu/opendata/) provides the Green Bank spectra. We used the [original survey](https://arxiv.org/abs/1709.03491) to identify observing sequences and the [orbital sources and code](../velocities/findings.md) to predict motion. No part of this test requires a prior detection in the public hit catalogue.
