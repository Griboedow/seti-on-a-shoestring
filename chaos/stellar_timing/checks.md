# Controls, limits and reproduction

## Timing and readout

The [selection](design.md) was fixed after an archive metadata survey. The [local design digest](design.json) preceded reading A. The [receiver digest](lock.json) covers the forecast, numerical procedure and A reductions before B and C retrieval. These are local integrity checks. The [output hashes](outputs.json) were recorded after measurement. Numerical cuts were developed with A. Failure there was retained.

Kepler Data Release 25 files came from the [MAST public archive](https://archive.stsci.edu/kepler/data_products.html) and its STScI cloud mirror. SHA-256 receipts cover [A](A_files.csv), [B](B_files.csv) and [C](C_files.csv). Of 1,940,850 cadences, 1,792,261 passed point quality and finiteness cuts. Timing fits used 1,629,968 after cycle coverage cuts. The [protocol](protocol.md) specifies how we handled short runs, variable waveform phase, slow modulation and simple clocks. These Kepler data were collected by the NASA Kepler mission and obtained from MAST at STScI.

## Recovery and failure cases

[Timing injections](sensitivity.csv) use the measured mean of alternating exposures as the pre-control pulse lag. They preserve each cycle’s differences across estimators and add a shared random error drawn with random sign from the star and block’s empirical split half-differences. This approximates the uncertainty of the mean under equal, independent split noises. It can miss shared systematics and errors driven by pulse shape. In 32 paired seeds per setting the input message changes while the background stays fixed. Recovery rates are illustrative conditional sensitivities, with no population interpretation.

* `fit_near` counts discovery steps within 5% of the input. `passed` requires all three blocks before the surrogate test. `pass_near` requires both. We score synthetic B/C parity directly under the fitted angle, without flipping labels for a better match. At 24 s V784 Cyg had 60 errors in 4,356 bits from nine passes and V2470 Cyg had 68 in 7,936 from 31. The bit counts condition on passing, which selects favorable trials.
* At 192 s a phase change of half a step in C, alternating bits and an 8.7-cycle sinusoidal displacement gave no passes. A message-free nearest-step quantizer on V445 Lyr passed all 32 noise realizations. Hard rounding to the detector clock was a single deterministic stress test per star. These were synthetic interventions. No claim is made that Kepler rounded the actual measured pulse times.
* A post-test [comparison](counterexamples.csv) includes the surrogate check for one representative injection per setting (seed index zero for each star). Both the message-free and detector-rounding controls passed on V445 Lyr, each with adjusted p = 0.001. Randomizing phases can erase either kind of quantization. The original alias exclusions only protected selected low-order ratios. The additional [readout check](readout.csv) measures the circular concentration of estimated pulse arrival in exposure units within each SAP split, then averages the magnitudes. Hard rounding gives 1.0, versus at most 0.120 on real data. We did not add this diagnostic to the frozen decision.
* The [timing cost](cost.csv) uses the simulated displacement before readout error. The interval width spans the 5th to 95th percentiles over the same runs, pooled across 32 seeds. A similar width can coexist with a changed distribution. These numbers say nothing about the energy needed to move a stellar pulsation.

An [additional breakdown](weak_signal.csv) explains a subtle failure in V445 Lyr. At 96 s every A fit recovered the spacing within 5%. None of the 32 trials cleared the harmonics 1–3 check in all three blocks. Forcing a binary decision even on rejected simulations gave 61 errors in 17,024 later bits (0.36%). A receiver can decode a planted message when told to try, yet lack independent evidence that the underlying measurement merits that interpretation. This diagnostic did not alter the test.

For a separate [waveform check](waveform.py), we took the 192 s simulation at seed index zero including its error draw. Within each measured cycle we interpolated the actual signal periodically and smoothed over three short cadences (Gaussian standard deviation). We added the difference between the shifted and original smooth profiles to the actual fluxes. We kept timestamps, missing samples, unsmoothed residuals and the original template, refit all five timing estimates and repeated grid selection. The largest block-level 95th percentile of the absolute combined timing error relative to the imposed arrivals was 2.04 s or less. This check is conditional on the original cycle boundaries, smooth interpolation and an available estimate of the next pulse. It tests recovery through the fitter, without simulating stellar hydrodynamics or new photons.

## Replay

From this directory, in the [repository environment](../../requirements.txt), `python verify.py` checks the compact tables, fit, reference draws, injections and saved waveform measurements offline. `python verify.py --cache` also verifies the source metadata, hashes all FITS files and refits the original and perturbed photometry without network access.

To populate the ignored cache and reproduce the research order, run the following. Archive listings can change. If a live metadata hash differs, the pinned sample and offline replay remain available.

```text
python sources.py
python fetch.py A
python cycles.py A
python grid.py --freeze
python fetch.py B C
python cycles.py B C
python validation.py
python injections.py
python diagnostics.py
python waveform.py --raw
python plot.py
python verify.py --cache
```

The cache contains 195,503,040 bytes of source FITS files plus listing metadata. `waveform.npz` holds the perturbed cycle fits, ordered like the saved cycle tables within each star and stage. The first archival creation used `waveform.py --save`. Normal replay compares to that file without overwriting it.
