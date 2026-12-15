# Do widely separated stars use a common radio carrier?

**No significant excess appeared after the velocities were assigned to the correct stars.** The most interesting cluster spanned six stars near 1,279.7 MHz. That frequency falls in the receiver's suppressed band. Even before removing the band, 477 out of 4,999 scrambled searches produced at least as large a maximum in a 10 kHz window. The adjusted p-value across six searches was 0.574.

## Why this test

The [2017 Breakthrough Listen search](https://arxiv.org/abs/1709.03491) required detections in all three primary pointings. An intermittently active relay might appear only once. If several relays use the same carrier in their respective stellar rest frames, their apparent frequencies will differ because of their velocities and the observer's motion. The test allows a single detection per star and looks for a population after correcting for both motions. It cannot cover arbitrary orbital velocities, deliberately variable carriers, phase coding, broadband signals or events below the original detection threshold.

## Sample

The [Green Bank Telescope release](https://seti.berkeley.edu/lband2017/downloads.html) includes 28,858,709 tabulated hits in 2,411 primary and 2,388 comparison scans. The 692 distinct primary names include some repeat visits. We used the [XHIP compilation](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=V/137D/XHIP) for a heliocentric velocity and its uncertainty. A direct HIP identifier and velocity were available for 653 names. A reported uncertainty of at most 1 km/s, a catalog position within 5 arcminutes and at least two comparison scans within 1,900 seconds in the same run left 510 stars and 10,198,142 primary rows.

We applied the [heliocentric correction](https://docs.astropy.org/en/stable/coordinates/velocities.html) at the [GBT reference location](https://greenbankobservatory.org/science/telescopes/gbt/) and approximated its derivative over 300 s. With velocities in km/s, the first-order stellar rest frequency estimate was f × (1 + RV/c)/(1 + v_observer/c). Frequency windows are much larger than the neglected higher-order terms. Measured stellar radial velocities can include unresolved orbital and spectral shifts.

Both branches required 1.1–1.9 GHz, S/N ≥ 25, nonzero drift and no nearby interleaved comparison detection within 600 Hz. In the first branch, drift had to match the observer's acceleration within 0.018 Hz/s. In the second, any nonzero drift was allowed if the *entire* comparison archive had zero hits within 600 Hz and at most five within 5 kHz of the measured frequency. This second branch was added after examining a partial release, so the survey is exploratory. The branches shared 40 rows.

## Results and independent checks

| Selection | Hits | Stars with hits | Most stars in 3 / 10 / 30 kHz | Null medians | Three scan-wise p-values |
|---|---:|---:|---:|---:|---:|
| Observer drift | 5,756 | 382 | 14 / 24 / 36 | 14 / 24 / 36 | 0.614 / 0.532 / 0.560 |
| Sparse comparison frequencies | 6,862 | 244 | 4 / 6 / 7 | 3 / 5 / 7 | 0.430 / 0.096 / 0.762 |

Each statistic is the largest number of *distinct stars* in any moving frequency window, without fixed bin edges. Each trial permutes stellar velocities within groups of about 25 stars ordered by right ascension. It leaves all of a star's measured frequencies, timestamps, drift rates and observatory corrections intact. Each trial repeats the full frequency scan. Spatial and observing-run confounding may remain. We use a Bonferroni factor of six for the two selections and three widths, apart from additional sensitivity checks. This calibration does not turn an exploratory selection into a confirmatory experiment.

![Frequency scan controls](shared.png)

The six names in the [10 kHz cluster](quiet_10000_peak.csv) are HIP 21556, 22627, 3419, 40774, 54872 and 92311. None of the eight contributing hits passes the receiver-only drift criterion. There are 3,095 sparse-branch hits inside 1.20–1.35 GHz despite the suppression described in the original article. We treated these rows as suspect and [repeated the whole search excluding that interval](no_notch_results.csv). The 10 kHz maximum dropped to three stars, with p = 0.999. The 1,380 MHz drift-matched cluster is in the heavily contaminated region discussed in the original publication. Ignoring stellar velocities gives 26 stars in 10 kHz there, compared with 24 after the correction.

[Injections](power.csv) quantify only the downstream matching algorithm. Adding a carrier to eight already-selected stars in the sparse branch, with independent Gaussian catalog velocity errors, gave a significant and correctly localized maximum in 184/200 trials. Five stars gave 0/200. The comparable threshold in the drift-matched branch was 29. These estimates omit telescope response, the detection pipeline, selection losses and transmitter orbital velocities. They cannot bound the prevalence of civilizations.

## Reproduction and credits

Run `python prepare.py`, `python filter.py`, `python shared.py`, then `python checks.py`. The first step streams approximately 10.77 GB in resumable blocks from the published HTTP link. The [block record hashes](blocks.csv) and continuous original row sequence document the downloaded version. There is no independent publisher signature. The input and outputs are credited to Breakthrough Listen and Enriquez et al. (2017), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The tables here are filtered and transformed. XHIP data are from Anderson & Francis (2012). The online catalog and the instrument hit list represent different dates.

See [selection counts](counts.json), [records](selected.csv), [scan metadata](scans.csv), [frequency trials](results.csv) and [reverse-sign checks](wrong_sign.csv).

