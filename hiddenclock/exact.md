# Inverting the light-time delay at the two cadence edges

This is a numerical check added after the [ambiguity test](ambiguity.md). It uses the same simulated detections and timing assumptions. A finer phase grid and direct inversion of the sine leave the main comparison intact.

| Wave | Span | Eligible | Original, 128 phases | Inverted, 128 | Inverted, 512 |
|---|---|---:|---:|---:|---:|
| None | Early | 1,525 | 404 | 404 | 404 |
| None | Both | 1,525 | 20 | 20 | 20 |
| Annual | Early | 1,526 | 753 | 754 | 755 |
| Annual | Both | 1,526 | 45 | 45 | 46 |
| Two years | Early | 1,523 | 1,266 | 1,267 | 1,272 |
| Two years | Both | 1,523 | 113 | 113 | 115 |

Entries count trials admitting two periods whose tolerance bands do not overlap. Without a wave only one phase is needed. The 512-phase grid also found solutions for the four combined records missed by the coarser grid. A finite grid still gives a lower bound. The bounds assume continuous nominal cadence windows, without individual frame readouts or barycentric variation in window length.

## Method

For each arrival interval edge y solve x = y − A sin(ωx + φ). The right-hand side has slope bounded in magnitude by Aω < 0.0001, so fixed-point iteration converges to a unique emission time. After four steps the forward residual was below 10⁻¹¹ day at every edge. The resulting emission intervals [Lᵢ, Uᵢ] generally have different widths. For every pair of cycle numbers nⱼ > nᵢ, impose

    (Lⱼ − Uᵢ) / (nⱼ − nᵢ) ≤ P ≤ (Uⱼ − Lᵢ) / (nⱼ − nᵢ).

Their intersection suffices because the corresponding intervals for the common epoch must then overlap pairwise. The original test uses relative cycle numbers. The [bounded512 column](exact.csv) also confines the epoch relative to BKJD 100 to [0, P], fixing an absolute numbering convention. For positive nᵢ this adds Lᵢ / (nᵢ + 1) ≤ P ≤ Uᵢ / nᵢ for every detection. With a two-year wave the bounded count is 1,268 early and 115 combined.

Run `python exact.py` here after [rebuilding the exposure arrays](findings.md#reproduction). The script uses an independent nearest-neighbor search and charge cut. It checks all 9,600 records for counts and eligibility, then checks the ground truth and all 18,288 original period endpoints on the eligible data. It also evaluates both new extreme periods by propagating their pulses forward. [Changed records](exact_changes.csv) give periods and epochs in days and orbital phases in radians for the finer grid.
