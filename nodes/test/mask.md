# Kepler-27 and the pulse left by a missing transit

**Kepler-27's large late contrast is sensitive to how we estimate the baseline.** Its two strongest direct contributions come just after gaps in the time series, while the underlying star is fading. A rolling median on the remaining data turns that slope into a positive residual. Two of the subtracted controls land on the opposite side of the same gaps and strengthen the result.

The [dynamical prediction](../forecast.md) for d → c already fails. It has 10 usable early episodes and 11 late, below the required 12 in each half. Its early contrast is negative. The diagnostic ranks below ignore that exclusion only to investigate why the later half looks interesting. We chose the [follow-up checks](k27_followup.md) after seeing the late score and two light profiles. They do not change the original test.

![Light drops around two Kepler-27 c transits, the median leaves a bright residual, similar effects recur at other masks, and injected pulses still appear with alternate baselines](mask_effect.png)

## What gave the excess its weight?

Using the original 9,999 time rotations, Q9–17 PDC-SAP has unfiltered upper rank 0.0001 and SAP has 0.0008. These use the same photons. The direct PDC-SAP term alone gives 0.0032. The normalized quarter sums in [the component checks](k27_diagnostics.csv) give

    29.68 − (−2.82) − (−22.85) + 13.92 ≈ 69.28.

Only 29.68 comes from the direct term. Two windows supply 86.5% of that direct sum. The entire Q10 and Q15 contributions together account for 84.4% of the four-time sum. Omitting both quarters for diagnosis leaves a rank of 0.1553.

| Episode | Weighted centre BKJD | Time after catalogue transit of c | Direct sum | Four-time sum |
|---|---:|---:|---:|---:|
| Q5, early 6 | 529.836 | 10.6 h | 3.58 | −0.38 |
| Q10, late 3 | 968.443 | 10.1 h | 15.88 | 15.99 |
| Q15, late 10 | 1407.059 | 9.9 h | 9.79 | 18.22 |

The separations are expected. From the [catalogue](../../relay/planets.csv), 67 orbits of d take 438.5995 days and 14 of c take 438.6265 days. This geometry selects almost the same time relative to the transit mask several times. The early occurrence has a slightly negative contrast.

## A prediction from the shape of the gap

The [survey](../../relay/protocol.md) masks the transit of c out to one full duration plus a long cadence on **each** side of the centre, about 5.67 hours. The median baseline uses 49 cadence slots. On a linear trend with slope m, the expected residual at an exposure t is exactly

    m × [t − median(time of the usable exposures in those 49 slots)].

Just after the gap the available times favour later samples. For the Q10 and Q15 windows, the median time is shifted forward by 2.7–4.9 hours. On a declining light curve the baseline is too low. Just before the gap the bias reverses. The subtracted control displaced by the period of c for late episodes 2 and 9 samples those earlier troughs around BKJD 967.55 and 1406.18.

We checked this prediction away from the test cadences. Measure mean residuals 0.27–0.51 day before or after a c transit. Estimate the local slope from the difference between medians 0.70–1.00 day out on opposite sides, excluding every direct or control exposure in the contrast. The 51 comparison intervals that share no exposure with the test give a Spearman correlation of +0.809 between the predicted bias and median residual, dropping to −0.010 after local linear fitting.

Some samples used for that slope also enter the running baseline. A [stricter comparison](k27_separate.csv) uses slopes 1.05–1.35 days out, disjoint from all 49-slot windows used for those residuals. It drops both sides if either comparison interval overlaps the original test. Among 40 intervals at 22 transits, the correlations are **+0.800 for the median and −0.058 for a local line**. Resampling whole transits 4,096 times gives respective 2.5–97.5% ranges of 0.642–0.907 and −0.381 to 0.266. Two other choices of slope intervals give similar results. The shared star and repeated periods limit independence.

## Does changing the baseline hide genuine pulses?

All three reductions keep the same scored samples and controls. The local line fits a slope and intercept over the same good 49-slot neighbourhood. The bridged median interpolates across missing transit samples for estimating the baseline only. No interpolated flux is scored. We inject additional light at the original dynamical times before each reduction and recalculate both the noise scale and the rotations.

| Late baseline | Score | Upper rank | Score with +1,000 ppm | Increase | Rank with injection |
|---|---:|---:|---:|---:|---:|
| Original median | 10.23 | 0.0001 | 19.55 | 9.32 | 0.0001 |
| Local line | 0.20 | 0.4599 | 8.86 | 8.66 | 0.0001 |
| Bridged median | 0.94 | 0.3362 | 9.63 | 8.69 | 0.0002 |

The alternatives lose the apparent excess while preserving most of the response to injected light. This is a sensitivity comparison on one realization. The local line also produces a large **negative** early fluctuation, with standardized score −3.25. It should not be treated as an exact noise model. [Both halves and the 300 ppm test](k27_reductions.csv) are included.

## How much can the trend explain?

Fit a Gaussian-weighted moving line with width 0.4 day and exclude every cadence used by the direct or control terms from training. Passing this smooth prediction alone through the actual masked median produces 41.61 units of late contrast out of 69.28 observed. Widths of 0.25–0.60 day give 37.18–47.44. The trend estimate can reproduce much of the effect even without those measurements. It leaves part unexplained and is a poor predictor of the realized early contrast. See [episode-level results](k27_trend.csv).

We also sampled 2,048 synthetic light curves per block size, using contiguous 8- or 24-cadence residual blocks drawn only from eligible training samples in the same quarter. We retained the actual gaps, fixed weights, original scale, clipping and median operation. With a flat baseline, none equalled the observed late contrast. Adding the estimated baseline to the same residuals gave 67/2,048 and 44/2,048 at least as large, corresponding to plus-one tails 0.0332 and 0.0220. These [conditional simulations](k27_blocks.csv) do not include uncertainty in the baseline or account for selecting this example after inspection. They diagnose sensitivity to the assumed noise process.

The transit masks share the same orbital clocks as the test. Randomly moving the weights around each quarter breaks this association. A small rotation rank can therefore overstate the evidence. Here the coverage failures, opposite early sign, lack of a robust late pulse and the measured slope effect give no basis for a transmitter claim.

[Exposure-level coefficients](k27_coefficients.csv) · [Local profiles](k27_profiles.csv) · [Comparison intervals](k27_shoulders.csv) · [Survey code](../../relay/model.py)
