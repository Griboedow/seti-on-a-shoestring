# A line that briefly tracked 3I/ATLAS

**Verdict.** A family of harmonics consistent with a common clock around 24 MHz explains why this group of hits deserves caution. Both the later frequency drift and the presence of the same family in multiple pointing directions work against a stable transmitter on the comet. There is no spatial confirmation of the 27 November detections.

## Search

The [Breakthrough Listen observations](https://seti.berkeley.edu/atlas/) include [two MeerKAT hit files](https://bldata.berkeley.edu/ATLAS/MeerKAT/) for November and December 2025. The non-duplicate-labelled monthly files contain 1,689,257 and 4,331,106 rows. Of those, 173,594 entries correspond to beam 0 with the Atlas label, across 38 scan groups. Repeated detections across beams and frequencies are not independent events. The files are thresholded summaries. They cannot establish a flux upper limit on their own.

[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) provides a topocentric range rate at each scan boundary. We queried 3I (C/2025 N1) from the [MeerKAT array location](https://skaafrica.atlassian.net/wiki/spaces/ESDKB/pages/277315585/MeerKAT%2Bspecifications). To first order, f_observed = f_rest × (1 − v/c), with positive v receding. The expected drift is −f_rest × a/c. The first-pass drift tolerance is the larger of 0.012 Hz/s and three channel widths divided by scan duration. This is a screening heuristic. The exact [seticore](https://github.com/lacker/seticore/blob/master/dedoppler.cu) drift grid includes power-of-two padding and is verified in beam_check.py. The model omits spin, transmitter motion, intrinsic drift and precision relativistic clock corrections.

We compared any two different scans, permitting missing detections in between. The limits were 8 Hz within a UTC date and 50 Hz between dates. In the complete set of 3,972 slope matches, 48 pairs met the frequency test, all within a single date. After a 6 Hz veto for another simultaneous beam, 44 hits with controls remained and none paired. There were 369 additional slope matches without a control beam and 11 pairs including such hits. See [counts](counts.json) and [all scan metadata](scans.csv).

**Pointing caveat.** During 27 November, only a single beam is present in the released data. Its static header position differs from the ephemeris by about 0.22 to 2.44 arcminutes during scans 19–24. On 21 November the offset is about 46 arcminutes. On 19 December it exceeds 10 degrees. The last two dates are useful for interference checks but cannot be treated as confirmed on-comet coverage. All 44 slope matches surviving the simultaneous-beam veto were in the December file. The header coordinates alone do not describe the telescope's tracking implementation.

## Why the most interesting match failed

Six successive 27 November scans, from 02:43 to 04:13 UTC, contained a line near 983.976 MHz. The inferred rest frequencies span 17.19 Hz. Only four of the six fit in a common 8 Hz interval. They were selected retrospectively. No discovery p-value is assigned. At 05:05 UTC the observed drift was +0.025 Hz/s while the prediction was −0.106 Hz/s. The offset from the median corrected frequency of the six scans had grown to 114 Hz. The simple constant-frequency model failed. A different transmitter could enter the same window later, so proximity alone does not establish identity.

![Frequency mismatch and drift](track.png)

If the line is harmonic 41, the same base frequency predicts lines near 864, 888 and 1,032 MHz at harmonics 36, 37 and 43. We searched harmonics 36 through 71 within 4 Hz, 0.017 Hz/s of proportional drift and 10 seconds in the same beam, correcting for the recorder time differences. The 41 and 43 pair appears in scan 22. In three other scans, on 19 November and 19 December, the 41 and 37 pair occurred in **all 64 beams**. This strongly favors common interference, without identifying a specific electronic device. See [beam counts](beam_check.csv), [pair measurements](beam_check_rows.csv) and [the track](track_984.csv).

For context, [Sheikh et al.](https://arxiv.org/abs/2111.06350) showed why related drifting signals matter for interference rejection. [Independent observations of 3I/ATLAS](https://arxiv.org/abs/2512.18142) reported no credible radio candidate.

## Reproduction

Run `python prepare.py`, `python search.py`, `python followup.py` and `python beam_check.py` in order. The first command downloads about 286 MB compressed and creates two local numeric archives. [November](metadata11.json) and [December](metadata12.json) record source hashes. The four Horizons responses with their exact query parameters are frozen alongside the code. Row numbers in each monthly file start at zero.

