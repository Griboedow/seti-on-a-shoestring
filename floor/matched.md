# Did the change spare the faint side?

The [orbital clock](../epoch/findings.md) and [fitted decline](findings.md) are known. We found no comparison of actual W2 scans at the same orbital phases across the two missions. This is a diagnostic on existing data. The [rotating-area model](../radiance/findings.md) predicts a large loss near phase zero and little near phase 0.5.

Use the published field scales. For each 2010 scan, take the nearest phase in each later visit within 0.025 cycles, then the median over ≥4 visits. Compare early minus later flux in the quarter of an orbit centred on each conjunction. Give each early scan equal weight. Require at least two on each side per season. Repeat at half-widths 0.10 and 0.15, split the later data by scan direction and delete one early scan at a time.

Use the same clock and scales for field stars. Rank the smaller of the two seasonal bright-side minus faint-side changes as a fraction of early mean light. The measurements share scans and calibration, and selection favoured this binary.

## Result

![LHS 1817 scan differences and both seasonal contrasts for all 250 controls](matched.png)

| 2010 reference | Loss near maximum | Loss near minimum | Difference |
|---|---:|---:|---:|
| March | 8.81 mJy | −2.22 mJy | 11.03 mJy |
| September | 11.86 mJy | 0.03 mJy | 11.83 mJy |

The smaller contrast was **8.37%** of the simple seasonal mean. The largest among [250 controls](matched_controls.csv) was 2.60%. This rank is descriptive. The controls contribute to calibration.

Seven [2010 scans](matched_scans.csv) per season fall in the windows. [Dropping any one](matched_sides.csv) leaves ≥9.50 mJy contrast with later seasons pooled, ≥9.36 mJy split by season. Little change near minimum remains plausible.

[Uncertainty](matched_errors.csv) · All 4,096 [spectroscopic orbits](../epoch/rv.csv.gz) yielded matches. Adding one Gaussian error per scan, shared across comparisons, gave central 95% contrast ranges of **7.82–15.20 and 8.57–15.33 mJy**. Faint-side losses spanned −4.69 to −0.04 and −2.11 to +2.14 mJy. These ranges hold calibration fixed and omit [blending](leakage.md) and period changes.

[Plan before calculation](https://github.com/Griboedow/seti-on-a-shoestring/blob/19333cf/floor/matched.md) · [Error plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/b7501fc/floor/matched.md) · Run `match.py` after `measure.py`. Both `matched_errors.py` and `matched_figure.py` run offline.
