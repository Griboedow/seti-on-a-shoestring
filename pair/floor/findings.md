# Does one side of the LHS 1817 infrared wave stay steady?

**The fitted faint side varies less than the bright side.** A follow-up measure of that asymmetry exceeded all 230 local comparisons after calibration. But the first test missed its threshold. When we measured brightness and modulation on separate scans, **8 of 148** field stars had at least as strong a correlation. Both measures use the same 2014–24 NEOWISE archive.

This pattern is compatible with a source that changes strength and contributes much less light at one orbital phase. Variable stellar regions and detector effects could also produce it. A constant faint side remains a possible description of the first harmonic, with no unique physical explanation.

![Fitted flux at opposite phases and control distributions before and after splitting the scans](floor.png)

The left panel shows deviations from each observing season's mean, grouping the even visits together and the odd visits together. The middle and right panels compare different statistics. Orange lines mark the binary.

## A prediction from the earlier decline

Between 2010 and the later visits, most of the [loss of light](../../floor/matched.md) occurred near maximum. In a simple model, an additional source of strength A contributes A(1 + cos θ), with phase zero at the original 2010 peak. If A varies between later visits, each change in mean flux M should equal the change in the signed cosine coefficient C. Then M − C stays fixed while M + C varies.

We fitted two harmonics to the [289 later scans](../../floor/target.csv) at 4.6 µm. Here “bright” and “faint” refer to M + C and M − C at the reference phases. An out-of-phase component can move the actual peak. The second harmonic can also change the true minimum. Each comparison uses separate constants for odd and even visits. We normalized each visit by the field median relative to each reference star's usual level in its season, excluding the binary and the star under test.

## Three checks, in order

**1. Original criterion.** The [first plan](plan.md) compared M − qC with a constant. Q is the weighted sum of squared residuals divided by visits minus two. We propagate the [covariance](visits.csv.gz) between M and C and allow the fitted sine and both second harmonic coefficients to vary. Smaller Q means a closer fit under the formal scan errors.

| Constraint | q | [Raw Q](raw.csv) | [Corrected Q](corrected.csv) |
|---|---:|---:|---:|
| Fixed mean | 0 | 4.11 | 4.87 |
| Fixed faint side | 1 | 1.44 | 1.53 |
| Earlier empirical ratio | 0.8 | 1.43 | 1.61 |
| Fixed bright side | −1 | 5.23 | 5.64 |

The corrected improvement from q = 0 to q = 1 exceeded 223 of 230 field stars, short of the 99% requirement. Even a [2% paired change](recovery.csv) inserted into each control gave **zero full passes**. Several controls have large changes in mean brightness. Adding the uncertainty of C to the error budget can lower Q even if only M changes. This test had little power to separate these explanations.

**2. Signed comparison.** After seeing that failure we [specified](sign_plan.md) a symmetric contrast, D = (Q at −1 minus Q at +1)/(Q at −1 plus Q at +1). The [corrected contrast](signed_corrected.csv) was **+0.573**, higher than all 230 controls. It was +0.352 and +0.688 by season and at least +0.438 after dropping any one visit. [Without calibration](signed_raw.csv) it exceeded 229 controls. The corrected perpendicular sine contrast exceeded 222, below the required rank. We chose the statistic after seeing the first result.

**3. Separate measurements.** To reduce the effects of fitting both coefficients to the same noisy observations we [split each visit](split_plan.md) into alternating scans in phase order. Eighteen visits had two adequately sampled halves. After removing a mean per season, M measured on A correlated at +0.360 with C on B. Reversing the halves gave +0.280. The average **+0.320** was positive for both seasons and stayed above +0.230 after deleting any visit. It exceeded [140 of 148 controls](split_corrected.csv), missing 99%. The [uncorrected average](split_raw.csv) was +0.273, above 142 of 148. The two halves still share calibration and slow variations.

## What size of change was detectable?

We added a 2.7-year sinusoidal change to both M and C in field stars, with a different phase per star and a common phase for their two halves. These are imposed changes in the fitted coefficients. They do not model source extraction.

| Imposed semiamplitude | [Signed test](signed_recovery.csv) | [Separate scans](split_recovery.csv) |
|---|---:|---:|
| None | 2/230 | 1/148 |
| 0.5% | 73/230 | 11/148 |
| 1% | 212/230 | 113/148 |
| 2% | 226/230 | 145/148 |

At 1% the separate-scan recovery was 76%, below our 80% sensitivity requirement. At 2% both tests met it. Inserting a change only in the mean, only in the cosine, with opposite signs, or only in the first half where applicable gave at most 5% passes. The observed wave need not vary sinusoidally across visits. These counts cannot establish a probability for its origin.

## Offline replay

Use the [project environment](../../requirements.txt) and run these commands from this directory. The [full-visit verifier](verify.py) independently fits all scans under each constraint. The [split verifier](check_split.py) rebuilds the two halves of the target and checks their correlations and deletion results.

~~~sh
python compare.py
python split.py
OPENBLAS_NUM_THREADS=1 python verify.py
python check_split.py
python plot.py
~~~

To rebuild the visit and [half-visit fits](halves.csv.gz), first run the [previous extraction](../../five/remnant/extract.py) to populate its cache and then run `python extract.py` here. This checks all 4,715 original fits, including the response to an added cosine with a changing mean.

[Two targets](../README.md) · [LHS 1817 history](../../LHS1817.md)
