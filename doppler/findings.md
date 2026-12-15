# Following optical emission around 13 planets

**None of 80 predictions passed the independent-night check after accounting for the search.** The most promising line, at 6764.762 Å in the frame of GJ 1214 b, was high in two groups of 33 spectra. Its score fell below zero on [73 additional nights](../repeat/findings.md). The survey recovered 280 of 320 artificial lines at 5% of the local stellar flux, but only 66 of 320 at 1%.

![Validation rank for every line, with recovery of artificial signals by brightness for each orbital model](survey.png)

## What we tested

Could a weak optical line move back and forth through a star's spectrum and emerge only when observations are aligned using a planet's velocity? We screened [4,864 archive entries](visits.csv) and used 1,190 calibrated HARPS spectra, one per **host and observing night**. They cover 10 stars, 13 planets and 424.65 hours of exposures. The host-night counts are not distinct calendar dates across the telescope.

[Fields & Goodman](https://arxiv.org/abs/2508.08628) searched individual stellar spectra for laser-like features. Combining spectra in a planet's frame is a familiar method in [exoplanet spectroscopy](https://arxiv.org/abs/1006.4364). In checking for parallel work we also found a [SETI Commons proposal](https://seticommons.org/problems/r3-oir-planet-frame-laser-coadd) for a closely related laser search. We make no priority claim. Our implementation measures exposure smearing, makes fixed predictions on separate nights, tests velocity permutations and measures sensitivity with artificial lines.

For each star we split observations chronologically. We estimated the stationary stellar spectrum and residual noise separately on each side. The [original design](protocol.md) searched 5000–6800 Å with masked intervals, using a circular orbit and five discovery peaks per planet. We added [three eccentric trajectories](refined.md) for two planets before testing them. The 16 tracks share some of the same spectra.

We integrated the predicted velocity sweep across each exposure. A line needed contributions from at least 70% of observing nights in each split. The peak wavelengths and trajectories stayed fixed in the check. We used the larger of two upper rank fractions, one from other wavelengths and one from assigning velocities to 19,999 shuffled sets of nights. Multiplying by 80 accounts conservatively for all scheduled wavelengths. Some individual circular tables retain the original factor of 65. The [combined validation table](validation.csv) uses 80 throughout. The [audit](summarize.py) checked all 16 prediction lists against their recorded hashes and verified unchanged wavelength indices.

| Planet and motion | Wavelength, Å | Discovery score | Later score | Wavelength rank | Velocity rank | Adjusted |
|---|---:|---:|---:|---:|---:|---:|
| GJ 1214 b, circular | 6764.762 | 4.08 | 2.54 | 0.00753 | 0.00730 | 0.602 |
| GJ 436 b, eccentric | 5507.761 | 3.86 | 2.01 | 0.02190 | 0.02820 | 1.000 |
| GJ 1132 b, circular | 5012.408 | 4.08 | 2.16 | 0.01909 | 0.02825 | 1.000 |
| L 98-59 c, circular | 5052.443 | 3.93 | 1.51 | 0.06649 | 0.07040 | 1.000 |

Wavelengths are air wavelengths on our logarithmic grid, with any constant system velocity absorbed in the label. Upper rank fractions of zero would be strongest. A strong discovery score is expected after searching tens of thousands of correlated grid positions. It does not provide an independent probability.

## How well did it work?

We inserted lines with a known orbital velocity and instrumental profile into measured spectra before fitting the stellar reference. A 5% injection means an unsmeared peak 5% of the local block-median stellar flux. The [calibration](inject.py) looks for a discovery peak within three grid steps of each insertion and compares it with the original fifth-best line. This approximates the selection of one additional line at a time. It avoids competition between all 160 artificial lines in a single spectrum. The later check holds the recovered index fixed.

| Injected peak | 0.2% | 0.5% | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cleared discovery threshold, out of 320 | 10 | 38 | 85 | 166 | 290 | 315 | 320 | 320 |
| Passed both stages, out of 320 | 10 | 35 | 66 | 138 | 280 | 313 | 319 | 320 |

The [sensitivity table](sensitivity.csv) shows large differences between stars. GJ 1214 b recovered none of its twenty 5% injections in the original two-stage screen. Bright π Men recovered ten of twenty at 0.2%. Orbital uncertainty, imperfect wavelength calibration, additional acceleration, winds, intrinsic line width or intermittent operation can reduce recovery. Several tracks use a circular approximation even where it is known to be inaccurate. These measurements do not set a universal limit on transmitted power.

## Checks with real features

The [frame test](frame_checks.csv) used Fourier shifts to compare spectra of the same star in a stellar absorption region at 5164–5187 Å and in the terrestrial oxygen band at 6867–6888 Å. In **20 of 20** host and time groups the stellar region aligned best with zero additional velocity. In **16 of 20** the oxygen band aligned best at the full observatory correction. The other four were the two halves of TOI-700 and L 98-59, each with a velocity span below 8 km/s. The latter fit intermediate corrections. These tests check the velocity sign and expose limits of frame discrimination at low velocity span.

- [π Men c](men.md) had five positive later scores near 5970 Å. Structure at the observatory predicted the changing response.
- [K2-18 b](k218.md) had no repeat across three different orbits. [TOI-700 d](first.md) illustrates the chronological test and its sensitivity.
- [GJ 1214 b](../repeat/findings.md) received a separate follow-up using spectra omitted entirely by the catalog signal-to-noise cut.

## Reproduction and credits

Run `python summarize.py` and `python overview.py` in this directory to verify and display the published results. For a fresh, compact reconstruction use `python replay.py "TOI-700 d" --inject`. For the full archive use `python fetch.py` with the supplied [selection](selection.csv) and [orbital inputs](orbits.csv). For a clean repeat keep a copy of the published result tables separately and use empty output directories for `results` and `refined`, since completed runs are cached. Run `python test.py`, `python inject.py`, `python refined.py` and `python frame_check.py` before rebuilding the summary. The full download is about 6.26 GB.

Based on observations collected at the European Southern Observatory under [26 programmes](programmes.csv). Every [archive record](manifest.csv) includes its programme, ESO identifier, source URL and SHA-256. [ESO Science Archive](https://archive.eso.org/) · [HARPS data specifications](https://www.eso.org/rm/api/v1/public/releaseDescriptions/72) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), operated by Caltech under contract with NASA.
