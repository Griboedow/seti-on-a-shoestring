# Can one flash predict another at the same star?

**No convincing repeat appeared.** We predicted when 694 nearby stars could have answered bright gamma-ray bursts. Among the 625 usable TESS light curves, six unusually strong peaks fell close to the forecast. Shuffling stars within each observing sector produced an average of 6.66 such coincidences.

We then used each plausible first peak to predict an optical response at the **same star after a different burst**. This narrowed the median timing uncertainty from 60 hours to 1.39 hours. We published 48 predictions for 31 stars before opening the reserved light curves. No second-sector maximum fell within two predicted errors. Eleven of the 48 windows had no usable coverage. Image motion explains the two weak peaks in the closest pair.

![Timing test, improvement in precision, high-score follow-ups and recovery of injected pairs](synchrony.png)

## Two public checkpoints

The [design](protocol.md) and [list of 1,091 visits](forecast.csv) were published in commit `b03c294` before this test accessed any target photometry. The [first-stage results](checkpoint.md) and [conditional forecasts](conditional.csv) were published in commit `c52d13d` before we opened the reserved visits. A and B refer to access order. Both use archival observations, so B can precede A in calendar time. These are public project records. No independent party administered the test.

The search concerns the nearby stars. The gamma-ray bursts serve as external clocks. [Corbet (1999)](https://doi.org/10.1086/316395) proposed using gamma-ray bursts for SETI timing. [Davenport et al. (2022)](https://arxiv.org/abs/2206.04092) applied the SETI ellipsoid to Gaia stars and historical events. [Cabrales et al. (2024)](https://arxiv.org/abs/2402.11037) searched TESS observations of 32 stars selected using SN 1987A. Here the discriminating prediction is that a distance error for one star must affect its responses to **unrelated clocks** in a calculable way.

## What makes the second prediction sharper?

If the burst is very far away, its light reaches the solar neighbourhood as an almost flat wavefront. A star at distance d and angular separation θ from the burst sees it before or after Earth depending on its position. A prompt reply from the star reaches us later than the direct burst by about

```text
delay = d (1 − cos θ) / c.
```

The delay tends to zero directly toward the burst, d/c at a right angle and 2d/c in the opposite direction. We compute the small finite-distance correction, advance the star using its proper motion and radial velocity, and solve for the arrival epoch in barycentric TDB. The Gaia coordinates already describe the star seen at the reference epoch. Moving the star backwards by an additional light travel time would double count that effect. [Numerical checks](checks.json) of all 1,091 visits reproduce the three geometric limits. A separate Astropy propagation differs by a median 0.026 s and a maximum 38.7 s, at most 0.00051 of a forecast error.

The [Swift archive](https://swift.gsfc.nasa.gov/archive/grb_table.html/) supplied the times, positions, redshifts and apparent brightness of the bursts. Our [clock list](clocks.csv) contains 368 localized events. The [sample](sample.json) uses 197 of them across both stages. A high BAT fluence or peak photon flux selects events conspicuous to a hypothetical gamma-ray observer. Precision is evaluated separately from the positional errors and [Gaia DR3](https://gea.esac.esa.int/archive/) astrometry, including the [magnitude, colour and latitude correction](https://doi.org/10.1051/0004-6361/202039653) to the parallax zero point.

In A, the median positional contribution from the burst is 22.5 minutes. The median distance contribution is 1.014 days. Ignoring stellar motion shifts predictions by a median absolute 0.54 hours and up to 12.34 hours. A common 20 microarcsecond parallax offset would move the median prediction by 17.4 hours. Our exact implementation and numerical cuts are in the [protocol](protocol.md) and [geometry code](predict.py).

For a given star, a small fractional distance error changes every geometric delay by the same fraction. We interpret the first pulse time as a noisy estimate of this error **only under the prompt-response hypothesis**. The second prediction uses the conditional mean and variance of two Gaussian timing errors sharing that parallax term. The remaining positional, motion and timing terms stay in the error budget. The model includes 10 minutes in quadrature for emitter location and response latency. A first peak caused by noise or magnetic activity will usually imply a spurious adjustment. The reserved sector tests whether that adjustment predicts anything.

## What happened in the light curves?

We retrieved all 694 primary and 397 reserved [TESS two-minute light curves](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html). Of these, 625 A and 365 B visits passed the predeclared crowding and coverage cuts, leaving 15,627,054 good samples. Each repeated observation of a system uses a different burst, a different sector, disjoint sector time spans and at least 30 days of separation. Eight previously studied TIC identifiers and six nearby duplicate fields were removed before photometry.

The detector scans every valid window in a full sector before comparing any time with the prediction. It scores positive three- and five-sample features that have support in several integrations, exceed both flanking baselines, have roughly comparable edges, appear in both aperture and corrected flux and pass centroid and sky-background checks. The two flux reductions share pixels. The detector score R measures contrast and shape. It has no direct Gaussian false-alarm interpretation.

For each star, the strongest accepted pulse receives timing weight exp(−u²/2), where u is its offset in predicted standard errors. The test sums these weights. The primary null shuffles complete measured peak records within each observing sector 99,999 times. This preserves the observing schedule and distribution of artefact epochs. A and B have a one-sided threshold of 0.025 each. The two most populated clocks contribute 185 of the 625 usable A visits, so we also check the effect of removing both.

| Test | Result | Upper-tail probability |
|---|---:|---:|
| A, all usable stars | 60.47 versus null mean 62.00 | 0.606 |
| A, higher burst brightness threshold | 30.02 versus 33.35 | 0.804 |
| A, negative excursions | 63.77 versus 57.61 | 0.122 |
| A, randomized phases at the same stars | 60.47 versus 59.80 | 0.449 |
| A, excluding GRB 200829A and GRB 200205B | 46.97 versus 46.95 | 0.492 |
| B, 48 transferred predictions | 0.0090 versus 0.0929 | 0.429 |
| B, maximum pair score | 0.0122 versus 0.3295 | 0.630 |
| B, shuffling inferred parallax corrections between systems | 0.0090 versus 0.1675 | 0.502 |

The [A statistics](discovery_test.json) include camera-stratified shuffles and ±20 microarcsecond shifts. Sector shuffling assumes approximate exchangeability within each group. It cannot exactly match every star's variability, crowding or detector position. The [B tests](holdout_test.json) average multiple B visits within each star, with all usable reserved visits in the sector shuffles. The individual parallax transfers also fail to beat the best single shared correction across the population. The best common offset, +0.1548 mas, was optimized on B and has no independent astrometric interpretation.

In A, 88 of 625 sector maxima lay within two errors and 51 had R ≥ 8. Six met both conditions. A supplementary [shuffled count test](robustness.json) gives p = 0.701. The leave-two-clocks-out check in the table is also supplementary. In B, all 48 nominated visits passed overall quality, but data gaps matter. [Coverage at the predicted times](window_coverage.csv) averaged 71.4% of the conditional timing probability for three-sample windows. Only 37 of 48 predictions had any valid three-sample centre within two errors. In a retrospective search of **all** accepted peaks within those intervals, the largest R was 2.81.

## Why the best-looking events failed

![Flare and rectangular fits for three stellar events, followed by difference images of one flare and two pointing shifts](followup.png)

**HD 97584, TIC 142591776.** This [highest-ranked pair](pair_rank.csv) had weak scores of 2.28 and 2.64. Its second peak missed by 7.02 hours, or 3.07 conditional errors. Both difference images show adjacent positive and negative lobes, including around a second bright image outside the target aperture. A small translation of the quiet image explains 85.2% and 84.2% of the squared pixel changes. A simple change in target brightness explains only 0.21% and 0.18%. In both visits all eight comparison stars moved into the same half-plane as their median motion. The directional cosines between that median and the image-shift fit are 0.997 and 0.9996. [The pointing checks](pointing.csv) favour a field-wide motion artefact. The exact cause of the motion is unknown.

**The six strong A coincidences.** All have Gaia BP−RP between 2.44 and 3.14. Their brightest excess pixels lie inside their apertures. We compared the [Davenport et al. (2014) stellar flare profile](https://doi.org/10.1088/0004-637X/797/2/122) and a rectangular pulse over ±45 minutes, integrating both over the actual cadence and fitting a linear baseline, event time, scale and amplitude. A residual ratio above one favours the flare fit. This retrospective comparison is descriptive. It cannot identify the physical mechanism on its own.

| System | TIC | R in A | Offset in timing errors | Box / flare residual sum of squares |
|---|---:|---:|---:|---:|
| LP 25-2 | 288634843 | 25.88 | −1.02 | 2.76 |
| UCAC3 261-111074 | 8246331 | 16.80 | −0.47 | 3.13 |
| G 253-6 | 289972535 | 12.48 | +0.62 | 0.99 |
| Wolf 750 | 88780481 | 12.36 | −0.54 | 2.14 |
| LEHPM 254 | 120506718 | 10.40 | +0.06 | 2.44 |
| 2MASS J18280234+7433238 | 367856400 | 8.32 | +0.98 | 1.51 |

[LP 25-2](https://simbad.idia.ac.za/simbad/sim-id?Ident=LP+25-2) is classified M4.0Ve and shows four other strong pulses in the sector. LEHPM 254 is the closest strong timing match. Its reserved window had essentially full coverage and a maximum local score of 1.61. The nominal B window of TIC 367856400 lay in a gap, so that star lacks a useful repetition check.

[G 253-6](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=G+253-6) merits a closer look. Its two-minute event fits the two profiles almost equally well. The [20-second measurements](fast_fits.csv) resolve a fast rise and extended decay, with a residual ratio of 1.17 favouring the flare template. These measurements sample the same event at another cadence. The decisive test is temporal. Across three unrelated bursts the predicted windows had about 77%, 100% and 94% probability coverage and local maximum scores of 0.93, 2.33 and 1.43. Several strong pulses occurred elsewhere, with the closest at 8.63 conditional errors. No repeat passed.

We compared spacecraft cadence numbers in [71 valid same-CCD neighbour checks](neighbors.csv) and inspected the [target pixels](pixel_differences.csv) for all six coincidences, both members of the best pair and an out-of-window control. At TIC 8246331's epoch, one comparison star brightened by 4.48 local noise units in corrected flux and 4.66 in aperture flux, short of the target contrast. The [out-of-window control](vetting.csv), FF And, showed an even stronger flare-like peak 25.5 errors away and 16 other strong pulses. [SIMBAD identifiers and classification references](identities.csv) come from its [TAP service](https://simbad.cfa.harvard.edu/simbad/sim-tap). Blended variability remains possible within a TESS aperture.

## What could the experiment have recovered?

[Post-pipeline injections](injections.py) added 6- and 10-minute rectangular pulses to real aperture and corrected flux, with continuous arrival phase, real gaps and a common distance-error draw for each pair. The amplitudes are multiples of each series' sector noise floor. The injection sample contains 96 systems with a usable repeat plus 96 without one, eight timing realizations per system and waveform. For repeat systems we drew one usable B visit per star. We reran the local detector and competed against every unaffected peak in the sector, checking the accelerated method against 20 complete rescans.

| Amplitude per integration | 6-minute pairs passing both timing and R ≥ 8 | 10-minute pairs passing both |
|---|---:|---:|
| 3 × noise | 0% | 0% |
| 5 × noise | 0% | 3.8% |
| 10 × noise | 36.7% | 44.5% |
| 20 × noise | 45.4% | 47.8% |

For the 10 × case the median injected corrected-flux amplitude was about 1%. [Recovery](recovery.csv) includes missed windows and competition from stellar variability. System bootstrap ranges for the 10 × efficiencies are approximately 30–43% and 38–51%. Injecting into processed data leaves the real background, centroid series and pointing noise in place. It cannot model pipeline attenuation of a real incoming pulse, crowding changes or the additional photon statistics of a bright signal.

A narrow [illustrative population calculation](sensitivity.csv) assumes that a random fraction f of the 225 stars with usable A and B observations responds to **both chosen bursts** with this waveform and amplitude, independently across stars. At efficiency η, the chance of zero strong pairs is approximated by (1 − fη)²²⁵. Substituting the measured 10 × efficiencies gives a 5% zero-count probability near f = 3.6% for six minutes and 3.0% for ten minutes. The model is deliberately restrictive. A response to only a few clocks, a beam missing Earth, a long intentional delay, a different pulse shape or a weak signal can evade the experiment. These values cannot bound the prevalence of technology or life.

## Reproduction

Run in this directory with Python, NumPy, pandas, SciPy, Astropy, Requests and Matplotlib. The commands below reproduce the main tests, supplementary shuffles and figures from shipped numerical tables without downloading light curves. The held-out test uses the frozen A predictions. The discovery script recomputes them on a rerun.

```sh
python checks.py
python inference.py discovery
python inference.py holdout
python robustness.py
python figure.py
```

To reconstruct the catalogue selection, run `python metadata.py` and `python freeze.py` in a separate working copy. These retrieve the Swift table, Gaia rows, [TESS target lists](https://tess.mit.edu/public/target_lists/target_lists.html) and [observing schedule](https://tess.mit.edu/observations/). The pinned [Gaia zero-point package](https://pypi.org/project/gaiadr3-zeropoint/0.1.0/) is verified by SHA-256 inside the ignored cache. Dynamic catalogues and service headers can change. [Input hashes](source_hashes.json), [clock rows](clocks.csv), [sector spans](spans.csv) and the frozen visits specify the reference run.

For a fresh photometric reduction, retain the frozen input tables and run the following. Archive product links and file hashes are in the [A](manifest_discovery.csv), [B](manifest_holdout.csv), [control](manifest_controls.csv), [pixel](vetting.csv) and [fast-cadence](fast_fits.csv) tables. The reference downloads totalled 2.74 GB of TESS products, plus catalogue and listing metadata. Large files remain outside version control.

```sh
python archive.py discovery
python detect.py discovery
python inference.py discovery
python archive.py holdout
python detect.py holdout
python inference.py holdout
python robustness.py
python support.py
python injections.py
python power.py
python vet.py
python pointing.py
python fast.py
python figure.py
```

This analysis uses public data from NASA's Swift and TESS missions, the Mikulski Archive for Space Telescopes, ESA's Gaia mission and the Gaia Data Processing and Analysis Consortium. The field checks also use MIT's [momentum-dump schedule](https://tess.mit.edu/public/files/Table_of_momentum_dumps.csv). No individual coincidence established a technological origin.
