# A spectroscopic clock for the infrared peak of LHS 1817

**The apparent early infrared peak is consistent with conjunction.** The previous estimate put the combined WISE 4.6 μm maximum about 22 minutes early in 2010. The updated orbit puts it about **4.7 minutes early**, with a central 95% resampling range from 18.3 minutes early to 9.2 minutes late. On a previously unused TESS light curve the new clock also predicted the optical double wave to within 0.003 cycles.

![Spectroscopic velocity curve, later TESS check and reconstruction of both WISE seasons](timing.png)

## Why revisit the clock?

The [moving illumination model](../rim/findings.md) peaks when the red dwarf is behind the white dwarf. The WISE maxima appeared to precede that time in both seasons. Period uncertainty accumulates over about ten thousand cycles. We [fixed a velocity analysis](https://github.com/Griboedow/seti-on-a-shoestring/blob/f570261/epoch/protocol.md) using the existing spectra. The infrared measurements and previously inspected calcium cores had already been studied. No photometric points entered the spectroscopic fit.

We fitted 24 [published velocities](https://arxiv.org/pdf/2004.11225#page=9) and 58 relative velocities derived here from [Gaia DR4 RVS spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html). The ground measurements cover just three observing groups. The Gaia spectra span 23 groups. We converted barycentric TCB times to TDB, removed the smooth spectral continuum, masked 300 km/s either side of the calcium triplet and built a median template excluding the entire group being measured. We compared native samples with the interpolated template. All 58 velocity maxima were inside the ±60 km/s residual search. The modeled orbital velocity has a common amplitude with independent zero points for the two instruments.

| Fit | Period difference from published estimate | Combined W2 peak relative to conjunction |
|---|---:|---:|
| Published period and epoch | 0 s | −22.1 min |
| Ground table alone, circular fit here | +0.077 s | −9.6 min |
| Gaia alone | +0.117 s | −3.6 min |
| Joint circular fit | +0.108 s | −4.7 min |
| Joint, shorter wavelength half of Gaia | +0.123 s | −2.3 min |
| Joint, longer wavelength half of Gaia | +0.078 s | −9.4 min |
| Joint, first-order eccentricity terms | +0.111 s | −3.9 min |

The joint circular solution has period **0.3099280274 days**, conjunction BJD TDB **2458357.72837** and velocity semiamplitude **125.88 km/s**. Scatter about the fit is 1.44 km/s for the ground velocities and 5.39 km/s for Gaia. The original [Winters et al. solution](https://arxiv.org/pdf/2004.11225#page=15) used a different model and weighting. This difference between fitted constants is **not a measured period derivative**. Our constant-period fit cannot distinguish every source of long-term timing error.

For the first-order variant we use the expansion in mean phase φ measured from the line-of-sight conjunction longitude. Its extra terms are K e cos(ω) [2 cos(φ) − cos(2φ)] and −K e sin(ω) sin(2φ), with φ in radians. We neglect the small shift between this longitude and minimum projected separation in an eccentric inclined system.

[Ground data](ground.csv) · [Gaia velocity estimates](velocities.csv) · [Fits](fits.csv) · [Omitted groups](omissions.csv)

## An optical test after fixing the answer

We [published a numerical forecast](https://github.com/Griboedow/seti-on-a-shoestring/blob/2d3a6f9/epoch/sector73.md) before extracting sector 73. The earlier analysis had located four two-minute light curves. Sector 73 covered the target without such a file in that archive path. The [TESS-SPOC full-frame product](https://archive.stsci.edu/hlsp/tess-spoc) provided 11,601 rows at 200-second cadence for TIC 71038757, including 7,231 quality-zero measurements with finite corrected flux.

The double wave should peak at orbital phase 0.25 modulo half a cycle. The corrected light curve retained 6,773 measurements in nine two-day blocks covering parts of 17 days. Its fractional semiamplitude was 0.5285%, with a formal block scatter of 0.0023 percentage points. The peak fell at **0.24710 with the updated clock and 0.27163 with the published clock**. The updated clock was closer in all 1,999 paired block resamples. Simple aperture photometry gave 0.24705 and 0.27158. Omitting flare clipping or the first harmonic did not reverse the result.

The four previous TESS sectors provide context only. For those we applied a midpoint phase shift to the earlier fits. Sector 73 was fitted from scratch under each prescription. Spots, evolving stellar modulation and the small number of time blocks limit the interpretation of formal errors. An accurate optical prediction helps validate the phase correction. It does not show that the optical and infrared variability have a common physical mechanism.

[Data identifier and hash](tess.csv) · [All sector 73 fits](sector.csv) · [Paired block resamples](pdcsap_test.csv) · [Five sectors](optical.csv)

## How much weight can the timing carry?

The March and September W2 maxima now occur at −0.0272 and −0.0024 cycles relative to conjunction. We weighted them by the inverse squared phase errors from the original fits. We resampled observing groups within each spectroscopic instrument and entire scans within each WISE season, keeping simultaneous W2 and W3 measurements together. Of 4,096 draws, all spectroscopic fits converged and 3,996 retained six distinct scans per season and band. The central 95% interval includes conjunction in every spectral variant. The planned criterion for a real advance **failed**.

Adding artificial shifts uniformly between −30 and +30 km/s to the Gaia spectra produced a recovered slope of 1.021 and 3.13 km/s RMS error in the increment. Rebuilding the templates with starting periods changed by −0.15 and +0.15 s gave joint differences of +0.119 and +0.108 s relative to the published value. Omitting any single Gaia group yielded +0.103 to +0.114 s. These checks do not capture all template bias or timing systematics. The long-wavelength half alone allows zero correction in its 95% interval.

The timing therefore gives little reason to reject illumination near conjunction. The [amplitude shortfall](../rim/findings.md) and the large decline in later years remain to be explained. None of these results calls for a technological source.

[Bootstrap intervals](intervals.csv) · [Template sensitivity](start.csv) · [Joint draws](rv.csv.gz)

## Reproduction

From this directory run `python velocities.py`, `python refine.py`, `python fifth.py`, `python robust.py` and `python figure.py`. The spectra and velocity table use the [shared retrieval code](../chromosphere/sources.py). This study uses the same [WISE single exposures](../phase/wise.csv) as the initial result. The public TESS-SPOC light curve is [available on AWS](https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/s0073/target/0000/0000/7103/8757/hlsp_tess-spoc_tess_phot_0000000071038757-s0073_tess_v1_lc.fits).
