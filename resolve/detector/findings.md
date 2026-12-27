# The 2010 W2 variation survives a different measurement

**LHS 1817 still varies when we sum the unsaturated 4.6 µm pixels directly.** A detector response learned from other stars predicts under 0.2% at the selected phases. The direct sums give **3.80 ± 1.18% in March** and **5.04 ± 0.35% in September**. These measurements weaken a shared detector explanation. They use the same WISE exposures that revealed the signal and cannot establish its origin.

![Direct W2 sums, catalog values and detector predictions on the same scan dates](scans.png)

**March is sensitive to rejecting one more frame.** A [subsequent transient-flag check](../colors/findings.md#what-changes-with-a-spike-veto) removed entire measurements with a bit-28 pixel. The flagged target pixel on scan 02781a was already omitted from the direct sum. Dropping its whole frame and recalibrating gives +3.59 ± 1.29% in March, below the three-error threshold. September stays at +5.08 ± 0.37%.

## Two stages

The [previous wing measurements](../../wings/findings.md) depended on the excluded core radius. Our [first plan](plan.md) used the core but vetoed an aperture if even one contributing pixel had a static or saturation flag. No target core had a saturation bit. Other flags left only **5 and 4 scans** at radius 3.5 pixels, below the eight required. The initial test is inconclusive. The smaller 2-pixel aperture retained 7 and 9 scans, giving +4.25 ± 0.66% in September.

After seeing these losses, we [specified a follow-up](missing_plan.md) before measuring harmonics. We reject missing pixels within 1.5 pixels of center and any saturation. Other missing pixels are omitted. For each offset, we use the median fractional light of the nearest 25 samples from clean calibration stars to estimate the lost fraction. We divide by the surviving fraction and reject losses above 5%. The largest accepted corrections cover **4.20% and 4.23%** missing light. This retained 12 frames in each season. The [coverage](coverage.csv) and [frame sums](points.csv) include both selections.

## How large is the detector effect?

All values below are signed cosine semiamplitudes divided by fitted mean flux, in percent. We fit an intercept and both quadratures at the [previously fixed phase](../../wings/protocol.md), weighting each scan equally after averaging repeats. Errors are delete-one-scan jackknife estimates. The [summary](summary.csv) compares the same dates as well as the full catalog sample.

| Measurement | March, 11 scans | September, 12 scans |
|---|---:|---:|
| Full catalog, 13 and 14 scans | +5.85 | +5.58 |
| Catalog on retained scans | +4.92 | +5.65 |
| Aperture sum before field calibration | +3.79 | +5.22 |
| Frame calibration only | +3.85 | +5.13 |
| Frame and detector calibration | +3.80 | +5.04 |
| Predicted gain alone | −0.02 | +0.18 |
| Weakest after omitting a scan | +3.18 | +4.80 |
| Largest held-out star coefficient | +1.66 | +0.35 |

The [apertures](apertures.csv.gz) use fixed sky positions including motion and parallax, fractional pixel areas and median sky 8–12 pixels away. The [response model](model.py) uses 9–11.5 mag stars seen at least four times. It fits log counts with star and exposure intercepts, a quadratic detector surface and sine and cosine of subpixel coordinates. We use 12 Huber iterations and a 0.01 penalty on the surface coefficients for nearly collinear terms. Only their combined prediction is meaningful. This tests smooth shared errors, including subpixel response. A bright target could have its own unmodeled nonlinearity or a variable blend.

March's lower amplitude partly follows from losing two scans. In the 11-second duplicate 02773a the direct estimate changes by −0.75% across the detector. At radii 2 and 5 pixels, the [calibrated amplitudes](fits.csv) are +4.43% and +3.71% in March, +4.73% and +5.08% in September. The [2-to-5 pixel flux ratio](concentration.csv) varies by +0.74 ± 0.42% and −0.37 ± 0.34%. Most of the variation remains in a large aperture.

## Checks on extraction

* We imposed the actual off-center missing-pixel patterns on clean [held-out stars](defects.csv.gz). At 3.5 pixels the [90th percentile absolute errors](mask_tests.csv) were 0.45% and 0.49%. The 507 and 297 accepted trials reused 115 and 38 star images across seven and eight source frames with defects, respectively.
* Six March and five September held-out bright stars had enough scans. We [injected](injections.csv) ±5.6% Gaussian point-source waves at 32 phases on each. Positive additions cleared the 3% threshold, three working errors and every deletion's sign in 170/192 and 160/160 trials. No zero or negative trial passed. For the three and two stars within half a magnitude, recovery was 80/96 and 64/64. Both seasons pass the follow-up thresholds. The trials share stars and do not simulate pre-detection saturation.
* All 56 image and mask files matched the [archived SHA-256 values](../../wings/downloads.csv). The [independent check](verify.py) reconstructs the harmonic estimates and repeats an actual pixel addition in each frame to check the linear sum used for injections.

Run `sh replay.sh` here for offline statistics from the saved aperture tables, including the [missing-pixel estimates](filled.csv.gz). Use `sh replay.sh --archive` for image retrieval, extraction and pixel checks. Run `python plot.py` for the figure. Dependencies are Python, NumPy, pandas, SciPy, Astropy, requests and Matplotlib. WISE data come from NASA/IPAC IRSA.

[Both targets](../README.md) · [All results](../../RESULTS.md)
