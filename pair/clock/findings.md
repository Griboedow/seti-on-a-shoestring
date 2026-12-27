# Which clock carries the faint W2 signal at LHS 1817?

**The spectroscopic clock led every tested frequency that slipped by at least one full cycle over the record.** A seasonal alias only 45.5 seconds longer came close. Within one cycle, a small shift improved the score. WISE favors the orbital neighborhood but cannot pin down a unique clock or identify what produces the signal.

![Weakest W2 projection versus offsets around the orbital and seasonal frequencies](aliases.png)

Dashed verticals mark the two reference frequencies. Dotted horizontals give the exact orbital scores. Horizontal offsets in the right panel are measured from the alias. Lines connect sampled scores.

## Give each clock its own prediction

We knew the [old WISE alias](../../phase/findings.md) and [positive later projections](../../five/remnant/findings.md) before this comparison. Following the [first plan](plan.md), each trial frequency learned one common sinusoid and two campaign baselines from **27 W2 scans in 2010**. We then measured the fundamental along that trial's fitted peak in each of 21 subsequent visits, allowing a second harmonic. The score is the weakest of four means split by time and season. The common fit changes the orbital score slightly from the earlier study, which averaged peak phases.

Of [244 alternatives](clocks.csv) separated by at least one cycle over 5,098.85 days, 80 explained at least 70% of the 2010 variance beyond the two constants. Seven of those had all four signs positive in raw flux. None of the 244 beat the orbital score, before or after [local calibration](../../five/remnant/scales.csv). All six additional closer trials also fell short on this first grid.

| Clock | 2010 explained | Raw minimum | Calibrated minimum |
|---|---:|---:|---:|
| Spectroscopic, 7.438273 h | 83.50% | +0.430% | +0.483% |
| Two fewer cycles per year, 7.450917 h | 83.85% | +0.376% | +0.463% |
| Scan frequency minus orbit, 2.018595 h | 83.63% | −0.307% | −0.446% |

The scan alias fits 2010 well but misses the later signs. The seasonal rival benefits from visits spaced roughly half a year apart. Its small deficit has no calibrated significance.

## A finer search after seeing the narrow lead

We [specified a resolution check](dense_plan.md) after seeing the first result. At each [grid spacing](resolution.csv) from 1/T through 1/(64T), the orbit stayed first among eligible alternatives at least one cycle away. Refining both twice-yearly neighborhoods to 1/(512T) gave **5,279 eligible comparison points**. The highest rival reached +0.392% raw and +0.465% calibrated at slightly different frequencies near the same alias. Adjacent points sample the same peaks.

Within one cycle, +0.09375/T gave +0.460% raw and +0.06250/T gave +0.536% calibrated. These are exploratory optima. The data are compatible with several nearby frequencies, with correlated errors or with changing phase on a synchronized star.

## Sensitivity

We randomly reversed whole visits about their weighted means, kept 2010 fixed and [added a wave](recovery.csv) at the orbital frequency and its own early phase. Among 256 paired trials per strength, a positive orbital score beat every eligible resolved rival on the first grid **1, 19, 66 and 156** times at 0%, 0.5%, 1% and 2% semiamplitude. At 1%, all 256 had four positive means. Winning the frequency comparison is much harder. This diagnostic assumes sign symmetry, retains the observed structure within visits and gives no discovery probability.

## Offline replay

From this directory with the [project dependencies](../../requirements.txt), run `python compare.py`, `python plot.py` and `python verify.py`. The plot script runs [the dense comparison](dense.py) and writes the resolution table. The verifier independently fits the first grid and projects the coefficients onto each learned phase.

[Two targets](../README.md) · [Earlier checks](../../five/README.md)
