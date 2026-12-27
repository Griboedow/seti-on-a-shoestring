# The two WISE bands vary, but a scan-by-scan prediction is fragile

**Both detectors show a March 2010 wave at LHS 1817. A fixed prediction from individual W2 changes to W3 fails when one scan is removed.** This limits claims about simultaneous changes beyond a shared phase. It does not erase the earlier evidence for modulation in each band.

## Test on separate arrays

The [catalog study](../../magnetic/paired.csv) reported 5.60% and 11.47% semiamplitudes on common scans. We [specified](plan.md) a simple transfer without fitting a period, phase or amplitude. Compare each 12 µm W3 fractional change to twice the change at 4.6 µm W2. This ignores the small catalog phase lag. Both series are normalized to their means on the exact shared sample.

Using separate field calibrations and [3.5-pixel image sums](../detector/findings.md), we obtained 11 matched frames across [10 scans](pairs.csv). Scan 02777a was previously flagged in W3. The W2 core cuts additionally lost 02758a and 02769a. There are no saturated W3 target cores. The [13 W3 images and masks](downloads.csv) are the same observations used for earlier [localization](../../shortwave/hosts/findings.md).

| Comparison | Correlation | Error reduction with 1× | With 2× | With 2× omitting 02766a |
|---|---:|---:|---:|---:|
| Both catalogs, all 12 scans | 0.91 | 69.0% | 79.2% | 79.1% |
| Both catalogs, same 10 scans | 0.80 | 58.7% | 52.1% | 28.3% |
| Direct sums, same 10 scans | 0.62 | 36.4% | 25.2% | −84.9% |

Positive numbers mean smaller squared error than constant W3. The [omission test](omissions.csv) recomputes both means. Removing the orbital sine and cosine separately leaves a direct residual correlation of 0.27. A single 11-second duplicate shows −0.75% in W2 and +7.55% in W3. The W3 error reduction after removing 02766a stays negative even with frame-only calibration (−40.9%) or uncorrected W3 sums (−28.7%).

The [target score](fits.csv) exceeded all three eligible W3 field controls. None passed before injection. Adding the expected signal to those stars restored a common change in **two of three**, below the 80% sensitivity gate. Only one also favored the doubled amplitude on every deletion. The other three comparisons using each field star's own W2 sequence also failed. Imposing the W3 aperture defect on 116 clean control images gave 1.10% absolute error at the 90th percentile. The 2- and 5-pixel transfers both failed with off-center loss correction. Vetoing all W3 holes at 5 pixels passed on just seven scans, an aperture-dependent exception.

## Can one scan explain either wave?

The [single-band audit](single_band.csv) reproduces the [original amplitudes](../../phase/harmonics.csv) using inverse-variance weighted catalog observations. Refitting after every single-scan deletion leaves these ranges of free semiamplitude on each full sample.

| Series | Catalog | Direct sums |
|---|---:|---:|
| March W2 | 5.41–6.39% | 3.20–4.58% |
| September W2 | 5.17–6.14% | 4.95–5.32% |
| March W3 | 10.72–12.34% | 10.18–12.74% |

The full March W3 image sample gives 11.34%. Restricting to the ten common scans gives 7.90%, with individual deletions spanning 4.06–9.43%. For March direct W2, reapplying the amplitude, uncertainty and sign cuts after each deletion passed only 5/11 times. September passed 12/12. The original check required deletion stability of the sign only.

## What changes with a spike veto

The [shape audit](audit_plan.md) found a [pixel spike](shapes.csv) on held-out J060532.58+604026.4 in scan 02766a. The brightest sky-subtracted pixel was 3.83 pixels off-center, with raw height 75% of the aperture sum before weighting its fractional area. On the target, the brightest pixel was unflagged, 0.65 pixels from center and 11.6% of the sum, near the usual 11.8%. The field outlier does not establish a problem on the target.

A [follow-up](spikes_plan.md) dropped entire measurements containing [bit 28](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4a.html#maskdef), then recalibrated both arrays. No bit 27 occurred. The [two W2 target flags](flags.csv) were already excluded as bad pixels, and 02758a was already absent. Dropping the whole 02781a frame as well leaves [March W2 at +3.59 ± 1.29%](w2_veto.csv), below three working errors. September stays at +5.08 ± 0.37%. W3 had no such target flag. The [nine-scan transfer](joint_veto.csv) still fails deletion stability. Only two field controls remain.

## Reproduce

Run `sh replay.sh` here for offline statistics and independent checks of injections, deletions, flags and catalog fits. Run `sh replay.sh --archive` to refresh the [AllWISE selection](stars.csv), verify W3 files, extract the images and repeat the pixel audits. This last step also requires the W2 images from `sh replay.sh --archive` in [the W2 study](../detector/findings.md). Dependencies are NumPy, pandas, Astropy, SciPy and requests. WISE data come from NASA/IPAC IRSA.

[Both targets](../README.md) · [All results](../../RESULTS.md)
