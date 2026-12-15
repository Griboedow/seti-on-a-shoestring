# How many calibration pulses can extra bandwidth save?

**On both Arecibo dates, eight bands with four pilots gave slightly more correct signs than two bands with twelve pilots.** The differences were 19 and 7 on the same events. Both paired intervals include zero. Twelve pilots on both sides gave a larger, clearer gain of about **17 percentage points**.

| MJD | Same nonpilot pulses | Two bands, 12 pilots | Eight bands, 4 pilots | Eight bands, 12 pilots |
|---|---:|---:|---:|---:|
| 58245 | 368 | 244 (66.3%) | 263 (71.5%) | 308 (83.7%) |
| 58298 | 372 | 236 (63.4%) | 243 (65.3%) | 300 (80.6%) |

The scores count positive real projections between the prompt and the 448–608 µs tail of PSR B1937+21. In an ideal replay with a known sign multiplying the whole tail, these counts are exactly the number of recoverable signs. They are **not decoded astronomical bits**. The first 640 giant pulses on each date were already used at 327 and 352 MHz. We added six [previously unused frequency bands](protocol.md) for the same events. Total sampled bandwidth rose from 6.25 to 25 MHz. This costs more collected radiation and processing.

We rejected 12 and 8 events with close neighbors. Each of the next 19 frames per date used evenly spaced pilots in the preceding 32-event frame. Each band had its own complex filters. The sum combines calibrated within-band prompt–tail products. Across individual bands, the 28 sign correlations at twelve pilots ranged from −0.090 to 0.129. The bands share pulse selection and propagation.

* The [four-pilot differences](decisions.csv) were +5.2 and +1.9 points. Their central 95% frame-resampling intervals were −1.4 to +11.7 and −5.1 to +9.7 points. Both beat the earlier empty window by over 15 points. This met the point criteria but leaves uncertainty about replacing pilots. Including the extra slots freed by fewer pilots gave 376/520 and 343/524 positive projections.
* At twelve pilots, the differences were +17.4 and +17.2 points with intervals of +11.8 to +23.3 and +12.3 to +22.0 points. Frames share calibration history. The intervals describe variation under resampling these frames.

## Does the sign vary in step across frequencies?

**Neither date passed.** The two interleaved sets of four bands [agreed](signs.csv) on 249/368 and 244/372 signs, above 187 and 182 in the earlier control. Negative counts were 80 and 93 on the first date, 88 and 96 on the second. But the [conditional calculation](../reference_age/agreement.md) already expected 235.7 and 234.8 agreements if signs were independent given their counts per frame. The upper tails were 0.0346 and 0.1208, both above the fixed 0.01 criterion. The model assumes exchangeable positions within a frame.

Common random, chaotic and alternating injected signs all passed. Independent flips for the two sets failed. **A common reversal preserves every agreement** and changes the expected count through the sign proportions. A simple alternating pattern works as well as an expanding map. Natural propagation provides a preferred phase without any transmitter. The [path geometry](../path_geometry/README.md) also makes independent control of the tail a substantial assumption.

## Reproduction

Derived from Nikhil Mahajan, [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We extracted short windows, fitted frequency-specific filters and simulated phase reversals. The [120 additional ranges](ranges.csv) cover 1.50 GB of compressed prefixes. The two original bands reuse the [previous cache](../reference_age/ranges.csv). The parser reads number buffers without executing serialized objects. The partial download cannot check the entire archive's digest.

Run `python verify.py` offline to check the [analysis plan](plan.json), [scoring code](code.json), [window times](layout.csv), [event masks](events.csv), [complex projections](phase.npz), [pilot budgets](budgets.csv), [correlations](correlations.csv) and an independent factorization on a [sample frame](example.npz). A full replay uses `python ranges.py`, `python evaluate.py` and `python verify.py --raw`. Use one BLAS thread. The raw comparison reloads the compressed prefixes and checks every saved window and projection.
