# What did ASAS-SN see from the ground?

**HD 139139 had no simultaneous V measurement in this release.** At LHS 1817 the ordinary optical double wave is visible, but we found no V brightening at the predicted infrared peak. A subtle signal could escape both checks.

## HD 139139

[Rappaport et al.](https://arxiv.org/abs/1906.11268) mention quiet ASAS-SN photometry. Our [prediction](plan.md) asked specifically about simultaneous observations. Of 251 [ASAS-SN V epochs](hd_v.csv) for [AP56547822](https://asas-sn.osu.edu/photometry/7703e6da-f8fd-5647-a719-353d6f63b6f2), six fall in MJD 57993–58078 around the dips. **None falls in any of the [28 published time boxes](closest.csv).** Camera bg at HJD 2457996.54173 is closest, 1.67 hours after event 2 ended. The gap is 1.65 hours even if we drop the entire clock correction. The archive warns of roughly 200 seconds of field-center uncertainty. Event 2 itself has about 0.44 h center and 1.25 h full-duration uncertainty. We tested the nominal boxes. With zero matches there is no measured depth, shifted score or rejection of an astrophysical dip.

The star's median V of 9.57 is brighter than [nominal saturation](https://arxiv.org/abs/1901.00009). Bleed corrections can recover flux, with uncertain fidelity at these depths. Camera bg showed **16,045 ppm** scaled median absolute deviation across 14 nights in the interval padded by 30 days. The six epochs have typical quoted errors of 18,400 ppm. Even granting one independent measurement at the center of **every** dip, perfectly known baselines and undiluted 67–408 ppm V deficits, the quadrature signal-to-noise estimate is just **0.064**. This hypothetical schedule is more favorable than the real one.

Other archive checks are bounded to their releases.

- The [NASA KELT field list](https://exoplanetarchive.ipac.caltech.edu/docs/KELT.html) places the target in S26, ending September 2015. [WASP DR1](https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPMission.html) spans 2004–2008.
- An [ESO ObsCore](https://archive.eso.org/tap_obs/sync) search for footprints containing the target with start MJD 57993–58078 returned [zero rows](eso.csv). This covers indexed footprints only. It cannot establish complete NGTS coverage.
- [ATLAS forced photometry](https://fallingstar-data.com/forcedphot/) requires an account. [Sky Patrol](https://asas-sn.ifa.hawaii.edu/skypatrol/) returned HTTP 503. We did not obtain Evryscope timestamps from the [project site](https://evryscope.astro.unc.edu/). These remain untested.

## LHS 1817

The [second plan](lhs_plan.md) used the same archive with an independent prediction. The [AP7019387](https://asas-sn.osu.edu/photometry/dd3471e0-4c1b-5a21-88ef-b6d27997f551) catalog position is 3.45 arcseconds northwest of the modern search coordinate, consistent in direction with the [proper motion](https://arxiv.org/abs/2004.11225) of 0.84 arcseconds/year toward the southeast. Median V = 13.62 agrees with the published 13.69 and is below saturation in flux. A two-pixel aperture of roughly 16 arcseconds radius can include neighboring light.

All [252 V observations](lhs_v.csv) span distinct UTC dates from 2013 to 2018 on camera bc. We fitted the two [fixed infrared frequencies and peak phases](../../pair/clock/clocks.csv) together alongside the spectroscopic double wave, allowing free sine terms and a separate annual baseline. The [coefficients](waves.csv) below are 100 times log flux. Errors use deletions of 25 occupied 60-day blocks.

| Cosine reference | Estimate | Block error |
|---|---:|---:|
| Orbital W2 peak | −0.501% | 0.309% |
| Seasonal W2 peak | −0.393% | 0.295% |
| Orbital minus seasonal | −0.108% | 0.444% |
| Twice the orbit at conjunction | −0.882% | 0.255% |

The double wave is consistent with tidal distortion. Its cosine stayed negative in every deletion. The positive orbital prediction fails both criteria, even shifting timestamps by ±200 seconds. There is little evidence for a reversed signal. An unusually bright point at HJD 2457391.93978 was retained. Removing it after inspection gives −0.603% orbital and −0.759% double cosine.

[Sign reversals of fitted residuals](injections.csv) by block recovered the two orbital criteria in 515/2,048 draws at +0.6% and 1,719/2,048 at +1.2%. With only a −0.5% double cosine, 27/2,048 passed. Adding +0.6% seasonal alone gave 0/2,048. The smaller orbital component could readily be missed. These rates assume symmetric block errors and fixed phases. They cannot correct attenuation in the archive or separate spots from other stellar variability.

## Reproduction

Run `python ground.py`, `python lhs.py` and `python verify.py` here with NumPy, pandas and Astropy. [extract.py](extract.py) optionally refreshes both public V CSVs and the ESO query with requests. We interpret HJD as UTC, convert to TDB and add the Sun's projected barycentric light time. The [checks](verify.py) repeat overlap without timing corrections and independently remove yearly means for the ground fit. Data from the ASAS-SN Photometry Database, [Shappee et al.](https://doi.org/10.1088/0004-637X/788/1/48) and [Jayasinghe et al.](https://arxiv.org/abs/1901.00009).

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
