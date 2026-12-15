# Recovering a polarization swing from two feed powers

**The two frequency sets show 139.3° and 143.9° of position-angle variation over the same 102 consecutive samples.** This is a reconstruction of a known astronomical effect. [Mckinven et al.](https://doi.org/10.1038/s41586-024-08184-4) report a swing of about 130° in FRB 20221022A. Here the input is a separate public release for a [scintillation study](https://doi.org/10.1038/s41586-024-08297-w) of that same burst. Our measurement uses neither the cross-feed phase nor a fit of the published angle curve.

![Two frequency sets agree on a smooth swing across the burst. Signal-to-noise drops strongly if the assumed rotation measure is halved.](swing.png)

## How two powers can recover a direction

A relative cable phase changes the cross product of X and Y. It leaves the feed power difference Q = |X|²−|Y|² unchanged. Faraday rotation gives different frequencies different projections of the same intrinsic linear polarization. Following the spectral modulation idea of [Ramkumar and Deshpande](https://ui.adsabs.harvard.edu/abs/1999JApA...20...37R/abstract), we fit the power difference across frequency to

`Q(f,t) = a(t) cos φ(f) − b(t) sin φ(f) + d(t)`, with `φ = 2 RM (c/f)²`.

The two fitted coefficients define a complex direction a+i b. The nuisance term allows a frequency-independent offset. We use |RM| = 40.39 rad m⁻² from the [published measurement](https://arxiv.org/abs/2402.09304). Reversing the sign conjugates the direction and interchanging the feeds adds 90° to the position angle. The absolute orientation and sense of rotation are ambiguous. Residual instrumental leakage, unequal response, scintillation and spectral evolution can all distort the curve.

## Independent channels, same burst

We measured 745 usable channels out of 1,024. The other 279 lacked off-window variance in at least one feed. Both fits used the same time interval and each frequency appeared on one side only. At 20.48 µs the longest run with signal-to-noise at least five in both sets lasted 2.089 ms.

| Frequency split or control | Full spans | Inter-set coherence | Median weaker-set S/N |
|---|---:|---:|---:|
| Even and odd, 372 and 373 channels | 139.3° / 143.9° | 0.986 | 13.31 |
| Upper and lower halves, 327 and 418 channels | 158.8° / 130.5° | 0.934 | 5.89 |
| Even and odd with half the rotation measure | Unreliable | 0.341 | 1.60 |

Coherence is the magnitude of the mean phasor of the difference in doubled position angles. The central 90% ranges in the primary sets were 123.8° and 124.5°. Signal-to-noise exceeded the incorrect-rotation control by a factor of 8.30. Both [predictions](protocol.md) for this reconstruction passed. The two sets share one telescope and one emission event.

The [separate sector test](../sector_track/README.md) needed at least 32 effective triples on each side of its time cut. Even before paying for tracking it had only 27.4 early triples at the primary resolution. A long visible swing can still be too short to acquire and test a hypothetical transmission.

## Reproduce

The [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) [archive](https://doi.org/10.5281/zenodo.13954067) is from Kenzie Nimmo and collaborators. Its [authors' analysis](https://github.com/KenzieNimmo/FRB20221022A_scintillation) uses the already dedispersed arrays. We normalize powers using the separate blank, solve the two spectral projections, crop the two windows and average time cells. Only [derived profiles](profiles.npz), [measurements](reconstruction.json) and [input identity](source.json) are included.

Run `python -B verify.py` offline to check the spectral fit, angle differences, support and summary. For a full repeat run `python -B retrieve.py --fetch` and `python -B verify.py --raw`. Run `python -B figure.py` for the plot. The original standalone reducer put a sibling archive reader first on the import path and stopped before opening any data. The [entry point](replay.py) loads the local reader first. Use `python -B replay.py` for direct reruns of the [locked computation](design.json).
