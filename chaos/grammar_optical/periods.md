# How much optical memory follows a periodic waveform?

**All 17 development targets that passed both surrogate comparisons lost their later memory crossing under at least one of two separate diagnostics.** Removing a periodic component brought 14 below the original margin. The remaining three were WASP-19, WASP-18 and KELT-14. Each lost the crossing when [published transit windows were masked](../grammar_transits/README.md) instead. These changes show which parts of the light curves support the predictions. They cannot establish a unique cause.

## The strongest crossing has a known stellar period

[Zhan et al., Table 1](https://oro.open.ac.uk/61163/1/Zhan_2019_ApJ_876_127.pdf#page=3) list a 3.965 ± 0.001 hour rotation period for TIC 31381302 from TESS sectors 1 and 2. In sectors 35 and 37 our independent period searches give **3.96574 and 3.96579 hours**. The four frequency components account for 59.8% and 56.1% of the corrected flux variance respectively. The later memory margin fell from 0.405 to −1.479 bits per prediction. Eight complete chunks were available in A and eleven in B, unchanged by subtraction. This is consistent with the previously reported rapid rotation. The fitted peak alone does not distinguish rotation from other periodic variability.

The four largest original B margins all had similar peak periods across visits. Only TIC 31381302 is compared here with a previously published stellar period.

| TIC | Period A, days | Period B, days | Original B margin | Residual B margin |
|---:|---:|---:|---:|---:|
| 31381302 | 0.16524 | 0.16524 | 0.405 | −1.479 |
| 437041669 | 0.26256 | 0.26253 | 0.369 | −2.264 |
| 354572301 | 0.31658 | 0.31663 | 0.342 | −2.108 |
| 160519380 | 0.24109 | 0.24109 | 0.222 | −0.276 |

## Overlap between the diagnostics

The sample contains the [26 A+B memory crossings](old_B_controls.csv) from the 775-target development panel. The separate nearby panel is outside this calculation. For each B visit the comparison below uses the unchanged 0.025-bit margin after Fourier subtraction and the independently specified selective-loss criterion for transit masking. We never apply the two operations in sequence.

| Later score fell below threshold | All crossings | Passed both original surrogate tests |
|---|---:|---:|
| Both diagnostics separately | 3 | 2 |
| Periodic subtraction only | 17 | 12 |
| Transit masking only | 3 | 3 |
| Neither demonstrated a loss | 3 | 0 |
| Total | 26 | 17 |

A missing transit ephemeris or inadequate coverage counts as no *demonstrated* transit loss. Only eight stars had matching ephemerides. The three B crossings left by both diagnostics were TIC 32869782, 219873323 and 267537284. All had failed an earlier surrogate comparison. All 52 visits retained enough data after periodic subtraction. Seven A visits and six B visits still passed the margin, with five targets passing in both. The A score here uses all A data, including the training samples. The original prediction and selection used a separate within-A split.

## Method and replay

Following the [development revision](revision.md), fit each visit separately on the quality-filtered barycentric time axis. Find the strongest single-sinusoid [Lomb–Scargle peak](https://docs.astropy.org/en/stable/timeseries/lombscargle.html) in corrected flux from 0.1 to 20 cycles per day, with a floating mean and equal sample weights. The fast grid has at least 16 samples per inverse visit span. Direct least-squares periodogram evaluations refine the five strongest interior peaks and the endpoints within their adjacent grid intervals. The winning period is a descriptive peak. It can be a harmonic, an alias or a product of the window.

Fit a constant plus sine and cosine at one through four times that frequency separately to the corrected and raw aperture fluxes. Subtract the sinusoidal terms and leave the sky channel, timestamps and cadence gaps unchanged. Rerank and apply the original frozen A predictor to each visit. All 26 use fixed grids. A negative margin can be large because a model that assigns little probability to new words can perform much worse than a fitted one-step model. Subtracting a periodic component can also suppress a periodic transmission. This diagnostic gives no probability of an artificial source.

Run `python periods.py run` in this directory to regenerate [all 52 visit results](periods.csv) from the original observations. Run `python periods.py verify` offline to check the recovered period and both apertures on a gapped synthetic example, reconcile the original B scores and verify the counts against the [masking results](../grammar_transits/targets.csv). The [script](periods.py) records separate fractions of variance removed for both apertures. The sky score stays fixed.
