# Can a known planet's orbit identify a radio carrier?

**None of the 931 apparent three-visit matches survived the direction test.** Of those matches, 928 came from the HD 260655 c search and three from TOI-2443 b. The lines followed a physically plausible Doppler path in the right time order. They also appeared when the telescope pointed several degrees away. A navigation frequency ratio independently predicts the spacing of the strongest lines.

The result exposes two limits of a catalogue search. Time permutations alone can make moving interference look compelling. A weak transmitter moving with a planet can also lose so much power within each spectrum that the original search never records a hit.

![On-target and comparison measurements, cross-band predictions, planet drift ranges and a sensitivity model](carriers.png)

## The test fixed before inspecting the hits

The [prospective protocol](protocol.md) and [selection](selection.csv) were published in commit `82482af` before this experiment read any hits. Earlier projects in this repository have used the same survey. The follow-up tests of frequency spacing and narrow comparison tracks below were developed after inspecting the selected lines.

We asked whether a stable carrier could move with a **particular known planet**, with no frequency correction by its transmitter. The unknown rest frequency absorbs the constant systemic velocity. An initial measured frequency then predicts subsequent frequencies and drift rates, allowing for the planet's Keplerian velocity and the Green Bank Telescope's motion around Earth and the Sun. We model the planet's centre of mass. Rotation at a particular latitude, transmitter manoeuvres and intrinsic clock changes can alter the prediction.

[Enriquez et al. (2017)](https://arxiv.org/abs/1709.03491) describe the survey of 692 primary directions. We used the [public 28,858,709-hit release](https://seti.berkeley.edu/lband2017/downloads.html), attributed to Breakthrough Listen under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [existing reduction](../network/prepare.py) preserves start times, pointing, S/N, drift and topocentric frequency rounded to Hz. Its [scan index](../network/scans.csv) includes interleaved comparison pointings, called OFF below. ON denotes the target star.

The [NASA Exoplanet Archive PS table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) contributed 118 default rows on 70 primary directions within 20 arcsec. Of 11 transit records, 10 on eight hosts had suitable published orbital solutions and corresponding HIP identifiers. This match can miss high proper motion hosts and intentionally excludes planets known only from radial velocity. [All matches](matches.csv), [the adopted parameters and paper links](orbits.csv) and [queries and checksums](catalogue.json) are included.

### Why only seven observing sequences?

We propagated 4,096 parameter draws per planet. At the centres of 10 MHz bins outside the 1.20–1.35 GHz receiver notch, at least half the draws had to meet the following conditions on all three ON scans. Absolute drift had to be 0.04–1.98 Hz/s, the planet contribution had to differ consistently from a host-rest carrier by at least 0.12 Hz/s, and departures from linear motion within a scan could not exceed 3 Hz at midpoint. Three distinct interleaved OFF scans were required.

| Planet | Start MJD, UTC day | Accepted bandwidth, MHz | First drift at 1.5 GHz, Hz/s | Host alone, Hz/s | Three-scan matches before OFF |
|---|---:|---:|---:|---:|---:|
| HD 219134 c | 57752 | 650 | +1.416 | −0.068 | 0 |
| HD 219134 c | 57755 | 650 | +1.410 | −0.068 | 0 |
| HD 219134 c | 57803 | 110 | −2.093 | −0.059 | 0 |
| HD 260655 c | 57645 | 650 | −1.353 | −0.079 | 928 |
| HD 97658 b | 57517 | 650 | −1.317 | −0.108 | 0 |
| TOI-2443 b | 57544 | 650 | −0.460 | −0.111 | 3 |
| TOI-260 b | 57522 | 240 | +1.978 | −0.074 | 0 |

The table shows median predictions at a common reference frequency, even when only lower frequencies passed. Only five planets had usable visits. Most rejected sequences exceeded the original ±2 Hz/s range. For example, 55 Cnc e would have contributed about +100 Hz/s at the observed time and 1.5 GHz. The [HD 219134 solution](https://ui.adsabs.harvard.edu/abs/2017NatAs...1E..56G/abstract) allowed three usable dates for planet c. No full match reached a cross-date test.

[ephemeris.py](ephemeris.py) uses [Astropy barycentric times](https://docs.astropy.org/en/stable/time/index.html) and [velocity corrections](https://docs.astropy.org/en/stable/api/astropy.coordinates.SkyCoord.html). We solve for inferior conjunction at minimum projected separation. With positive planetary velocity toward the observer, the frequency scale is proportional to (1 + v_correction/c)/(1 − v_planet/c). At transit the circular planet's frequency derivative is negative. The search uses nominal 300 s intervals. Sampling uses independent quoted errors without a covariance matrix. The [TOI-260 study](https://ui.adsabs.harvard.edu/abs/2024A&A...688A.216H/abstract) favours a circular model but weakly constrains the eccentricity. Our corresponding result is conditional on that solution. Eccentricity and periastron uncertainties also broaden the [HD 260655](https://ui.adsabs.harvard.edu/abs/2022A&A...664A.199L/abstract) and [TOI-2443](https://arxiv.org/abs/2411.09417) predictions.

## The false positives

The 21 selected ON scans contained 146,175 recorded hits and the 21 OFF scans 155,592. Among 11,084 eligible first-scan hits, 3,632 supported the first predicted drift. Of these, 931 started a full three-scan track compatible with at least three common orbital draws. Frequency differences had to agree within 15 Hz and drifts within 0.025 + 0.065 |predicted drift| Hz/s. The median HD 260655 c track matched only **four of 4,096** draws. The many lines were strongly correlated.

* **Time order matters.** Every nonidentity permutation of the three ON lists within each sequence gave zero full matches even before OFF filtering. Reversing the reported drift sign also gave zero. This contrast by itself would make the true ordering look exceptional. Moving interference has a time order too.
* **Direction is decisive.** Every track had an OFF hit within 160 Hz of at least one measured ON frequency, well inside the registered 600 Hz veto. Even ignoring that wide cut, every compatible orbit for each of the 931 tracks predicts an OFF hit within 30 Hz at one or more comparison times. The final count is zero for all 6⁷ = 279,936 time assignments, including the observed assignment. The registered upper-tail fraction is 1.
* **An independent narrow check gives the same answer.** A parabola through each set of three measured ON frequencies predicts OFF frequencies within 15 Hz in all three comparisons for **929 tracks**, and in two for the other two. Shifting every prediction by +250 or −250 Hz gives zero such hits at any comparison time. The comparison directions were 3.89°–12.85° away, many times the roughly 8 arcmin survey beam.
* **Interchanging the beams** gives 31 three-visit matches before veto and zero after. Using a midpoint frequency convention gives 1,055 before veto, and reversing the argument of periastron by 180° for the eccentric systems gives 980. Neither leaves a candidate. These alternatives reuse the original selection.

[All stages](stages.csv), [individual associations](associations.csv), [time permutations](permutations.json) and [narrow OFF checks](moving_veto.csv) retain the evidence. The unit counted is a distinct first-hit row for each visit and trial.

### One line predicts three more

The HD 260655 c pointing contained a strong signal at **1,575,422,165 Hz**. It moved down by 645 Hz between the first and third ON visits. The interleaved OFF values follow the same curve to within 2.85 Hz. In the first scan alone, its frequency multiplied by 115/154 predicts a second observed line at **1,176,451,613 Hz** to within 3.73 Hz. The [GPS interface specification](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf) gives that ratio for L5 and L1. The adjacent multipliers 114/154 and 116/154 predict two additional strong lines. Across all six pointings the largest of the 18 absolute residuals is **4.25 Hz**. See the [measured values and predictions](examples.csv).

A broader pattern confirms the common frequency scale. Among 707 first-visit matches from 1,570 to 1,580 MHz, alternate sorted lines set a 1 kHz grid offset. Of the 353 others, 352 land within 15 Hz of that grid. In the 1,170–1,185 MHz group a 500 Hz grid predicts 106 of 107 held-out residues. Moving either grid by a quarter step predicts none. These spacings were identified after seeing the groups. Together with the OFF tracks this strongly favours radio navigation interference. We have not assigned a particular satellite.

### Two visits are insufficient

The [106 two-visit associations](two_visits.csv) that passed local OFF checks were diagnostic only. At HD 97658 b all 83 lie between 1,602.419 and 1,602.697 MHz, around the 1,602.5625 MHz GLONASS channel listed in the [ITU satellite navigation tables](https://www.itu.int/dms_pubrec/itu-r/rec/m/R-REC-M.1787-5-202407-S%21%21PDF-E.pdf). Their anchor frequencies recur within 600 Hz in a median of 131 OFF scans from other runs. Controls 5 MHz higher and lower have median zero. The other 23 associations, at TOI-2443 b, have a median of 190 such recurrences. Every two-visit association recurs in at least 83 other OFF scans. None localizes to the target.

## What could the search actually recover?

The [independent sign check](orientation.json) excluded all eight target stars. Similar nonzero slopes in adjacent primary visits predicted 392,038 isolated line pairs with increasing frequency for positive drift and 760 with the reverse convention. Correlated interference makes these counts useful for sign calibration only. The [empirical drift grids](grid.csv) have steps 0.00985304 and 0.00956649 Hz/s, with missing steps. Each selected scan uses one of the two. The [scan table](scan_modes.csv) identifies them.

We generated 4,096 independent orbital and frequency draws per accepted sequence. Of **28,672** total, **24,030** met the physical support cuts at their actual frequencies. Quantizing to the measured grids and applying the real OFF lists recovered **22,661** tracks, or 94.3% of in-range draws and 79.0% overall. Adding Gaussian scatter of one channel and one drift step gave 22,652 recoveries. Removing a visit made three-row recovery impossible. An additional 252 explicit insertions into local slices of the measured lists reproduced the faster matching test, including the failures. See [injections](injections.csv) and [verification](verification.json).

This high recovery assumes three catalogue entries already exist. For a tone crossing a rectangular channel of width Δν during an integration Δt, an optimistic single-channel power fraction is min(1, Δν / (|drift| Δt)). The two data modes have about 2.8 Hz channels and 18 s integrations. Applying this approximation to all three scans, only **25 of 24,030** in-range tracks would retain S/N ≥20 from an unsmeared S/N of 25. At an unsmeared S/N of 100 the corresponding count is 3,955. This simplified calculation omits the detailed spectrometer response, noise fluctuations and the search pipeline. It cannot replace injections into raw spectra.

**The main limitation is weak-signal sensitivity.** Shorter integrations or correcting the orbital motion before averaging could test many signals missed here. This experiment provides no evidence of an extrasolar transmitter and gives little leverage on faint ones.

## Reproduction

Use Python with NumPy, pandas, SciPy, Astropy and Matplotlib. The optional catalogue refresh also uses requests. The [network project](../network/findings.md) describes the shared reduced archive and scan index. If the reduced files are absent, [network/prepare.py](../network/prepare.py) reconstructs them from the roughly 10.8 GB public source. The supplied tables and figure can be inspected without downloading that file.

Run in this directory with the local reduction in place.

```sh
python ephemeris.py
python archive.py
python search.py
python injections.py
python audit.py
python verify.py
python figure.py
```

The versioned [orbital table](orbits.csv) fixes the catalogue snapshot. Run `python catalogue.py` only for an intentional NASA query refresh. New catalogue versions or changes to IERS tables can change a future rerun. [audit.json](audit.json) summarizes the post-selection checks.
