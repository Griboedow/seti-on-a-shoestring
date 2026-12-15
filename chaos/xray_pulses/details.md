# Measurements and replay

## Spin and ordinary variability

The [NICER archive](https://heasarc.gsfc.nasa.gov/docs/nicer/mission_guide/) gives photon arrival times. We recover local **spin phase** from intensity. Neither electromagnetic field phase nor an absolute phase connection through gaps is available here.

Of 90 held-out blocks long enough to attempt a fold, 58 passed the clock cuts. Apparent periods spanned 1.23690–1.23714 s for Her X-1 and 4.78443–4.80048 s for Cen X-3. In every retained block, the first half's even-detector mean profile and the second half's odd-detector profile correlated at least 0.93 across 16 phase bins. This check shares the fitted clock. Details are in the B, C and D block tables. The narrow gate contains 37–40% of photons.

Her X-1 visit 3602020601 had only 3 of 399 stronger Fourier controls, yet Q was 0.395, the antipodal control 0.399, and detector agreement 60%. Its other visit gave Q = 0.347. Reporting only the first single-visit rank would miss all three failures. The [joint shuffles](controls.csv), [Fourier controls](omnibus.csv) and fixed or alternating [periodic injections](injections.csv) produced no passing visit. Detector agreement alone is uninformative because both groups observe the same accretion variability.

[Pulse shape and absorption can vary naturally](https://arxiv.org/abs/2410.22218). We used standard cleaned event lists without an additional background, dead-time or live-detector correction. The Cen X-3 data postdate [NICER's optical light leak](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/light-leak-overview/). The 1 keV cut and simultaneous detector groups do not remove shared systematics. Sample selection by compressed size favours high counts.

## What the simulations measure

The [injections](injections.csv) use 32 payloads per depth and visit. Error rates are weighted by the number of four-spin words. At 20% depth a quarter-cycle shutter active on half the spins removes about 3.75% of all photons for Her X-1 and 4.00% for Cen X-3. Cost here means expected detected photon loss. The full-spin comparison has shallower attenuation and longer duration. It does not impose equal maximum attenuation, engineering difficulty or power.

| Held-out data at 20% peak depth | Her X-1 | Cen X-3 |
|---|---:|---:|
| Known frame, peak / outside bit error | 9.63% | 5.02% |
| Known frame, peak alone | 8.57% | 3.96% |
| Known frame, total counts on same peak injection | 22.92% | 13.34% |
| Known frame, full-spin attenuation, total counts | 23.02% | 13.99% |
| Blind frame accuracy, peak / outside | 90.94% | 95.98% |
| Visit cuts passed with the original spin gate | 40/64 | 96/96 |

For Cen X-3 at 10% depth, holding the pulse profile fixed while preserving each spin's detector totals gave 2.77% bit error for the ratio and 9.92% for the peak. On real profiles these became 20.54% and 20.08%. The ratio removes a common gain in the idealized case. Its denominator also introduces noise and may vary differently from the peak. A stationary Poisson model gave just 2.46% ratio error.

In the separate [reacquisition audit](audit.md) the [same attenuated photons](audit.csv) passed the visit cuts at 20% depth in 10/16 fixed-gate and 7/16 refitted trials for Her, versus 24/24 either way for Cen. The refitted totals at 10% and 40% were 0/40 and 40/40. A preliminary replay showed that CSV-rounded interval boundaries can shift individual photons. The audit reconstructs exact boundaries from the FITS good times and requires exact unmodified count agreement before thinning. No validation threshold was changed.

## Reproduce

Tested with Python 3.14.3, NumPy 2.4.4, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3 and requests. Run in this directory.

* `python verify.py` reads only compact local files. It checks the receipts, recomputes Q independently from the pulse profiles, repeats all controls and registered injections, and aggregates the separate audit from its per-block scores.
* `python archive.py A B C D` fetches about 295 MB into ignored `scratch/` from the saved source URLs. The stage manifests bind compressed SHA-256 digests. `python verify.py --cache --audit` additionally checks the full event lists, reruns the folds and repeats the photon-level audit. No network is used by verification.
* The original sequence was `archive.py select A`, `fold.py A`, `test_words.py A`, followed by `archive.py B C D`, `fold.py B C D`, `test_words.py B C D` and `audit.py` via Python. The optional live `select` query checks the frozen catalogue and object listings, which may change with archival reprocessing.

The pulse archives hold unsigned counts indexed by complete spin, detector parity and phase bin. Rows of the matching block table give offsets, lengths, clock fits and exclusions. Text receipts normalize CRLF to LF. The audit score array uses block, draw, depth and component axes. Each of the two consecutive nine-element groups holds eight metrics in the order in `evaluate` and the word count. The last field is absolute midpoint phase error in rotations.

