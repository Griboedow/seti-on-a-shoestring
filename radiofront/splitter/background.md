# The moving fringe has a different Faraday rotation

**The ripple seen away from the peak lacks approximately the entire interstellar rotation measured on the pulse.** That is consistent with a foreground signal or instrumental contamination. The [fixed-path prediction](findings.md) had already failed. These follow-ups investigate its cause using the same data. The archives do not identify a particular emitter or receiver component.

![The apparent rotation of the moving fringe lies about 217 rad/m² below the pulse in UHF. The broader S-band curves peak in the same region.](faraday.png)

## Test against a foreground

Interstellar magnetic fields rotate the angle of linear polarization by RM × wavelength squared. A pulse from ASKAP J1839−0756 carries about +214 to +221 rad/m² of rotation according to [Lee et al.](https://arxiv.org/abs/2501.09133). If a receiver removes that rotation from **all** data, a local signal that never traversed the plasma can acquire the opposite apparent RM. Comparing a pulse to its surroundings cancels a common correction. The published files have names ending in `.ar.RM` but do not fully specify the correction.

We [fixed this comparison](faraday.md) after seeing the moving path and polarization-rank results, before calculating the rotation-measure spectra. The first and last quarters of each recording supplied Q and U projected onto the moving fringe. UHF chose between offsets of +214 and −214. We carried the negative sign to S. In both bands and both quarters it beat the pulse RM.

| MeerKAT subarray | Apparent pulse RM | Apparent fringe RM, first / last quarter | Fringe minus pulse | Nominal resolution |
|---|---:|---:|---:|---:|
| UHF | +0.25 | −216.50 / −217.25 | −216.75 / −217.50 | 13.82 |
| S | +6.50 | −212.50 / −222.00 | −219.00 / −228.50 | 215.33 |

All values are in rad/m². The extra digits locate maxima on a search grid. Resolution here means π divided by the span of wavelength squared. **S alone is a poor measurement of the offset.** In [separate ASKAP observations](rm_controls.csv) on February 6 and March 15 we recovered +213.75 and +218.00 rad/m² on the pulse itself.

The [weaker-quarter advantage](faraday.csv) had rank 1/4,096 in each band under sign flips of 32-channel groups. For 16- and 64-channel groups the worst rank was 3/4,096. Omitting individual blocks of 32 UHF channels left both background peaks between −218.00 and −216.00. Comparing coherent power at this predicted RM over 229 delay curves, the selected path ranked fifth and first in UHF, first and first in S. Sign symmetry and block exchangeability can fail. The ranks are diagnostics on an already selected feature.

[Simulated additions](faraday_recovery.csv) at twice each measured spectrum's RMS recovered the correct sign in 64/64 trials per sign. The same test passed 0/64 insertions at the pulse RM. An independent cosine and sine calculation reproduced the [six spectra](rotation.csv.gz) and [block ranks](rm_blocks.csv).

## What the polarization geometry rules out

A split copy of one scalar wave produces a rank-one complex polarization matrix at the path delay. For orthogonal copies its trace, the total-intensity ripple, must vanish. We [estimated the matrices](coherence.md) separately on interleaved channels in 112 blocks of 32 channels across both outer quarters and both bands. A prediction from one subset to the other reduced the squared error relative to predicting zero by 94.4% on average. The [trace alone](rank_groups.csv) contributed 33.2%. In the [traceless controls](rank_controls.csv) the 99.5th percentile was 2.34%. An orthogonal splitter is a poor description of this background.

The full matrix improved prediction by another 4.62 percentage points over a single component. But this **cannot establish multiple illuminators**. In the UHF time-split check, the second component added 8.56 points. A [noiseless rank-one example](bandwidth.md) rotating with RM = 214 rad/m² gave 7.32 points solely from mixing across frequencies. With eight channels the figures fell to 4.62 and 1.70 points. In S the narrower fits lost most predictive power. The [block-width results](bandwidth.csv) limit interpretation of the apparent rank.

## Check with the imaging reduction

The [independent reduction](imaging.md) used the same dishes and observation. Its supplied time array has 300 entries for over 13,000 rows and implies another date if interpreted as MJD seconds. We aligned broad intensity profiles and assumed the published two-second cadence locally. Their correlations were 0.901 and 0.928. This cannot exclude gaps farther from the pulse.

The fixed fringe failed the [imaging test](imaging.csv) in both bands. The phase transfer from early to late intensity ranked 28/229 and 9/229 in UHF and S. The beamformed spectra gave 1/229 in both. Adding the measured beamformed wave in units of each channel's scatter gave 1/229 on both arrays even with ±60 s timing errors. Flux scales and interferometric responses differ. The discrepancy does not locate the signal.

## Two limits on interpretation

A [static leakage model](leakage.md) allows a different three-component gain from I into Q,U,V in each channel. We fit one set of time samples and tested the other. In UHF, a 10% cap saved only 13.0% and 17.9% of squared error relative to predicting zero in the two quarters. Using the other samples' measured polarization directly saved 89.8% and 93.9%. Noiseless 10% leakage was recovered exactly. [Individual S-channel predictions](leakage.csv) were poor even from polarization itself. This comparison disfavors small static leakage as the whole UHF effect. It does not test time-varying mixing or multiple receiver paths.

If the motion came entirely from [Earth rotating a fixed baseline](geometry.md), the equivalent oscillatory lengths would be [35.4 m from V and 38.1 m from I](sidereal.csv). [Omitting frequency blocks](sidereal_blocks.csv) gave 35.0–36.1 m and 36.8–38.8 m respectively. The two ranges differ. A 27 m limit, twice a dish diameter, still retained 97.8% of the V score and 95.5% of the intensity transfer. With the same fitted coefficients, ordinary quadratic drift and the sidereal model differ by less than 0.020 rad even at 2.625 GHz over the recorded interval. These are conditional scales. There is no unique baseline or evidence for a particular terrestrial transmitter.

## Replay

After [the main analysis](findings.md#reproduction), run these commands from this directory. The imaging files add about 107 MB of downloads to the checked cache.

```sh
python coherence.py
python verify_rank.py
python bandwidth.py
python imaging.py
python faraday.py
python verify_faraday.py
python plot_faraday.py
python geometry.py
python leakage.py
```

[Independent regression with explicit time and channel indicators](verify_rank.py) and a Hermitian eigenproblem reproduced all 112 [primary blocks](rank_blocks.csv). The [RM control protocol](faraday_checks.md) separates the direct ASKAP measurement, alternate block sizes and shifted paths.

A complete replay of this directory reproduced all 30 saved arrays, tables, parameter files and figures byte for byte in the repository environment.
