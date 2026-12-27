# Two TESS periods, two catalog positions, one resolved Gaia eclipse

**TIC 150322222 was already a published candidate.** The two transits in the T16 catalog recur at roughly 21.5 days. The intervening 10.75-day predictions fail in other sectors. A deeper eclipse follows a different phase of the 21.5-day cycle. Gaia resolves that deeper loss on TIC 150322222. The shallower events could belong to the same star, but TESS alone cannot establish that here.

This is a reanalysis of [existing TESS measurements](findings.md). We recorded [the timing test](southern_plan.md) after seeing the original period result and [the position test](host_plan.md) after the timing comparison. The reserved sectors had already been used for the original test. We did not refit either period.

## The missing middle transit

[Roth et al., The T16 Planet Hunt](https://doi.org/10.3847/1538-4365/ae5b6c) list two sector 8 transits against **both** positions in [Table 1](https://content.cld.iop.org/journals/0067-0049/284/1/19/revision1/apjsae5b6ct1_mrt.txt). These are candidate assignments to the same TESS observations. The separation is 11.6 arcsec, about 0.55 TESS pixel.

| Position | TIC | Gaia DR3 | T16 period (days) | Epoch (BTJD) |
| --- | ---: | ---: | ---: | ---: |
| A | 150322222 | 5481831003731432704 | 10.7519 −0.0057/+0.0056 | 1519.1041 ± 0.0085 |
| B | 150322220 | 5481831003731433088 | 10.7550 −0.0058/+0.0057 | 1519.1031 ± 0.0088 |

A's T16 predictions at BTJD 1519.1041 and 1540.6079 both coincide with deficits. They are **two published periods apart**. The middle prediction at 1529.8560 falls between usable samples at 1529.0532 and 1530.4698. That sector could not test the middle event. Other sectors can.

![TESS sector 8 contains a gap at the intervening prediction. Across all sectors only even cycles at the published T16 period reach the two-aperture threshold.](southern.png)

The [locked deeper sequence](locked.csv) starts at BTJD 1488.51931 with a period of 21.49856 days. Twice A's T16 period agrees within the published uncertainty. Yet its first tabulated transit comes **9.086 days after** the preceding deep prediction, at phase 0.423. The two sets of dips are distinguishable in time.

| [Fixed predictions](alias_windows.csv) | Training, 3 h | Reserved, 3 h | Training, 6.11 h | Reserved, 6.11 h |
| --- | ---: | ---: | ---: | ---: |
| Deeper sequence | 6/6 | 3/3 | 7/7 | 3/3 |
| Halfway between those eclipses | 2/10 | 0/3 | 2/10 | 0/3 |
| T16 even cycles | 10/11 | 4/4 | 10/11 | 3/4 |
| T16 odd cycles | 0/8 | 0/3 | 0/8 | 0/3 |

Each entry counts windows reaching three empirical units in both apertures among windows with at least two samples. The figure uses the 6.11 h duration from the published fractional width. Shorter windows give median losses of 56.1 versus 5.4 electrons per second in the larger aperture for the deep and T16 even sequences. These are medians of event medians. [Measured episodes](alias_events.csv) include isolated excursions.

The secondary pattern is sensitive to window width. Adding twice the accumulated timing uncertainty to each side of the catalog window leaves only one of four reserved even cycles above threshold. In [1,000 phase translations](alias_scores.csv) the even-cycle reserved score has upper ranks of 1.2% and 1.7% at the two fixed widths. Neither clears the original 1% criterion. These descriptive comparisons include translations with at least one usable cycle, while the original test required two. Unequal eclipses in an eccentric binary could explain the two phases. Blended signals are another possibility.

## Which star lost light?

At BTJD 1381.05586, 42 minutes after a deep prediction, [Gaia measured](host_gaia.csv) **23.37% less light from A** than the median of 72 other visits. B was 1.24% brighter than its median 0.084 s later. TIC 150322221, just 5.97 arcsec from A, was 2.64% below its median 0.079 s later. These resolved measurements locate this event. They cannot directly locate the other phase.

![Median TESS difference images rotated so A lies on the left and B on the right. The deeper loss is near A. The even T16 signal is weaker and the odd predictions have little coherent loss.](host.png)

The display uses medians of registered 3 h difference images after a sky, reference-image and gradient fit. It uses a wider scale on the left. The position test fits each original image separately. It includes [all supported windows](host_windows.csv), even those without a significant dip. The image test uses quality-zero samples from the extraction before the timing test's running-median edge cuts, so the counts differ.

For each [image pair](host_fits.csv), subtract the mean central image from the average of flank medians 6–18 h away. Fit two signed Gaussian amplitudes at A and B. The B coefficient divided by their sum gives a position diagnostic with A at zero and B at one. Noise and profile errors can take it outside that range. We repeated the fit at three profile widths, two window durations and two sky models, resampling whole sectors together 5,000 times.

* **Deep losses favor A.** The upper end of every [95% sector interval](host_summary.csv) was at most 0.142, well short of the midpoint 0.5. The signed centroid projected along the same axis was 0.02–0.07.
* **The weaker host remains uncertain.** All point estimates favor A's side. But some plane-only fits admit zero total signal under sector resampling, making the position ratio unstable. In sector 10, for instance, the fitted three-hour sum changes sign with the sky model. A shared host is plausible. The images do not support assigning both sets of events to A with confidence.

## Prior reports and the other southern pair

The [catalog audit](southern.csv) records the queries, source tables and checksums from 27 December 2026. A was already an unvetted target in [Kostov et al. table 2](https://vizier.idia.ac.za/viz-bin/VizieR?-source=J/ApJS/279/50/table2), record 261242. The [TEQUILA master table](https://vizier.idia.ac.za/viz-bin/VizieR?-source=J/A%2BA/704/A317) has entries within 1.15 arcsec in sectors 7, 9 and 11. [Ogunwale et al.](https://doi.org/10.1051/0004-6361/202555521) flag the first two for systematic noise. Neither table gives a period for this position.

For [TIC 375033106](https://exofop.ipac.caltech.edu/tess/target.php?id=375033106) and [TIC 375033107](https://exofop.ipac.caltech.edu/tess/target.php?id=375033107), 13.26 arcsec apart, we found no published counterpart to the [63.35393-day test](../south/findings.md) or the failed 67.00877-day fit. Identifier and period searches included half and double periods. Both stars have [AllWISE](https://wise2.ipac.caltech.edu/docs/release/allwise/expsup/sec2_1a.html#var_flg) variability flags `01nn`, low in the first two bands and unassessed in the others. This does not establish optical constancy.

The 40 arcsec cones centered on the two primary targets include both neighbors. Checks included [southern TESS binaries](https://doi.org/10.3847/1538-4357/abefcd), [IJspeert et al.](https://doi.org/10.1051/0004-6361/202141489), ASAS-SN, Gaia DR3 variability, [Liu et al. and their erratum](https://doi.org/10.3847/1538-4365/aebf96), [EMONT GOLD and supplemental](https://doi.org/10.5281/zenodo.24886982), ExoFOP, RAVEN and other public candidate lists. SIMBAD queries timed out. Identifier searches in OpenAlex and Zenodo do not cover every attached table. No priority claim follows from an empty search.

## Offline checks

From the repository root, run the following commands in the project environment.

```sh
python isolated/repeat/southern.py
python isolated/repeat/southern_check.py
python isolated/repeat/southern_figure.py
python isolated/repeat/hosts.py
python isolated/repeat/host_check.py
python isolated/repeat/host_figure.py
```

The independent checks reconstruct event windows, reserved ranks, Gaia visit comparisons and nominal two-position fits. The saved image inputs are in `host_stamps.npz`. To regenerate them from the [training](train_files.csv) and [reserved](test_files.csv) TESScut ZIPs, use `hosts.py --extract` after the [original extraction](findings.md). The catalog audit is a dated snapshot and is separate from the offline replay.
