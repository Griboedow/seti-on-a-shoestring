# A false brightening from a real transit

**Eight of twelve other stars passed our flash test when we added only dimmings.** None passed before the addition or after correcting the mask. This explains the only [TESS prediction](../facets/checked.csv) that passed validation.

![An ordinary dimming predicts the positive signal in TOI-1408 and creates it at other stars](leakage.png)

[Korth et al.](https://arxiv.org/pdf/2407.17798#page=8) give a fitted orbital parameter of 4.42587 days and a mean transit interval of 4.424703 days. We had treated the former as a constant transit clock. By sector 86 our mask was 12.1 hours late. The published mean ephemeris places [88 measured transits](midpoints.csv) within a median absolute error of five minutes. Of 2,268 good later exposures inside the expected transits, 1,987 escaped our masks.

Subtracting four fitted harmonics spreads part of the unmasked dip into its surroundings with the opposite sign. A triangular dip alone [predicted](sectors.csv) a median +138 ppm at the selected phase. Predicted and measured amplitudes have rank correlation 0.818 across 18 sectors. Both exceed the [follow-up targets](protocol.md). We knew the original scores before this diagnostic.

| [Nine later sectors](tests.csv) | Positive | Median ppm | Upper rank |
|---|---:|---:|---:|
| Original | 9 | +172 | 0.00003 |
| Add the correct transit mask | 3 | −11 | 0.448 |
| Same mask, inject +172 ppm | 9 | +166 | 0.00001 |
| Use mean clock throughout | 3 | −7 | 0.707 |

In [92 later control sectors](controls.csv), adding only the dip raised the estimate every time. The median change was +151 ppm. Each [comparison star](control_tests.csv) had six to eight later sectors. No additional sectors for TOI-1408 appeared in the [two-minute lists](lists.csv) or [full-frame product check](footprint.csv).

**Replay** after the [survey](../facets/findings.md) with `schedule.py`, `footprint.py`, `stars.py`, `stars.py --get`, `test.py` and `figure.py`. The control selection uses overlap, detector, brightness and position.
