# Which candidates still deserve telescope time?

**27 December 2026** · [Prior work on both stars](precedents.md) · [Testing artifacts](../resolve/README.md) · [Independent telescopes](../outside/README.md) · [Two observing priorities](../pair/README.md) · [Project](../README.md) · [All results](../RESULTS.md) · [Earlier work](../ARCHIVE.md)

**No case yet identifies a technosignature or biosignature.** Our first choice for further observing is LHS 1817. The infrared variation changed substantially, appears close to the binary and can be tested across wavelengths. An active binary has several ways to produce a real anomaly.

**Follow-up** · [New tests for all five observing priorities](../five/README.md) include a weaker infrared signal at LHS 1817 and a detector check on HD 139139. The table below records the starting assessment.

## New evidence since the previous review

[Kepler-731 and Kepler-856](../dropped/remainder.md) were the two untested predictions for flashes partly removed by the pipeline. We retrieved all 16 remaining quarterly image series. **Neither repeated** in 95 and 21 orbital windows on different channels. That brings all eight nominees to **0 matches in 715 windows**, including the previous 599. The test recovered 672/672 simulated 2% flashes if only the core was removed and 0/672 after complete removal.

## Observing priorities

The order reflects the strength of the measurement and how clearly a new observation could separate explanations. The available data do not support numerical odds for life.

| Priority | What remains | Observation that would change the assessment |
|---|---|---|
| 1 · [LHS 1817](infrared.md) | Two 2010 WISE visits showed a 5.80% and 5.63% variation at 4.6 µm. Both precede the same decline. A single radio flare plus a steady source is still sufficient. | Repeat full-orbit photometry near 4.6 and 12 µm simultaneously during a bright state. Separately, [paired 3 GHz observations](../radioclock/findings.md) could falsify the stable radio wave. |
| 2 · [KIC 8633785](timing.md) | Infrared losses fell short of a single opaque shadow model at all three visits. The best optical and infrared timings still differ by over two days. [KIC 9962694](../transitfront/veil/giants.md) has a larger timing gap. | Resolve nearby light and obtain simultaneous optical and infrared measurements through a fade. Dust and stellar variability remain plausible. |
| 3 · [HD 139139](clocks.md) | Raw and calibrated K2 images share the same 28 dip times. Hiding one detector column removes most of the depth. Gaia missed every event. | Capture the same dip with independent detectors and resolve the two stars. A second analysis of the K2 pixels cannot do this. |
| 4 · [C48](infrared.md#other-surviving-measurements) | A 130-day astrometric prediction cut squared error by 51%. The period nearly matches the Gaia scan pattern. Spectra had too little power to decide. | Measure independent stellar velocities to about 1 km/s across several months. This tests an ordinary companion. |
| 5 · [HD 202410 B](infrared.md#other-surviving-measurements) | A 33% excess at 12 µm survives a neighbor fit. It comes from one visit. A similar-looking shorter-wavelength match depended on calibration. | Check whether resolved emission follows the moving star. A stationary source and co-moving dust predict different positions. |

**Radio watch.** [MLc1](radio.md#what-remains-open) is the radio event whose origin we would most like to localize. All three later sky predictions failed toward HIP 13402. The largest positive response came from 8.11° away. Only a new event localized independently could give the star a convincing connection.

## Cases where apparent support fell away

* [J1643−4505](radio.md#formal-passes-with-an-ordinary-explanation) had a formal interval pass. A neighboring pulsar closely matched the extra pulse. A message-free periodic replica passed 210/512 trials.
* [HD 61518](timing.md#did-two-analyses-independently-find-a-code) appeared in two code searches using the same two TESS sectors. Of 705 additional six-bit words, 537 were constant. Only 76 of the remaining 168 had even parity.
* [PG 1225−079](radio.md#what-remains-open) has known enrichment in refractory elements. The titanium discrepancy falls to 1.16 standard errors with the ultraviolet iron estimate. [K2-18 b](infrared.md#other-apparent-matches) shows broad molecular absorption, but the predicted sulfur features fail the cross-band check.
* [2013 XY20](earlier.md) still merits an astrometric check. The apparent orbital discrepancy changes sharply with the force model and the observing stations included.

## Scope and reproducibility

We screened all **324 entries** in the [starting index](https://github.com/Griboedow/seti-on-a-shoestring/blob/491e14c/RESULTS.md) and reviewed the archive separately. The entries include simulations, instrument tests and multiple analyses of the same observations. We grouped related signals and checked selected numerical claims using 131 stored data files across five offline scripts. Only the two remaining Kepler forecasts received previously unexamined sky data in this review. A failed prediction narrows the specific model tested. Sparse coverage or poor simulated recovery leaves the physical question open.

| Review | Offline verification from the repository root |
|---|---|
| [Radio, optical spectra and reflections](radio.md) | `python review/check_radio.py` |
| [Eclipses, flares and apparent codes](timing.md) | `python review/check_timing.py` |
| [Dips, clocks, alignments and bursts](clocks.md) | `python review/check_clocks.py` |
| [Infrared, astrometry and atmospheres](infrared.md) | `python review/check_infrared.py` |
| [Moving sources and small bodies](earlier.md) | `python review/check_earlier.py` |

The [Kepler replay](../dropped/remainder.md#reproduction) uses the frozen phases and verifies the new inputs by digest. The [LHS 1817 replay](infrared.md#recheck) compares repeated reductions of the same observations. The checks are deliberately narrower than reprocessing every archive.
