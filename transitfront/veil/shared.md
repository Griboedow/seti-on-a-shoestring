# Can one common calibration explain the J1812 colors?

In the retrospective two-hour subset 26 of 28 pairs exceed the nominal bound. Allowing extreme calibration shifts, two individual quoted errors leave one marginal discrepancy, and three leave none when dates are assessed separately. A steady unocculted component and a survey calibration should nevertheless be **common to all dates**. We will check the feasibility of that condition. This is a retrospective model diagnostic.

Write the measured flux F in each filter in units of its nominal PS1 baseline. Let A be the actual unobscured total flux divided by the stellar flux and B the reciprocal of stellar flux. The loss of direct starlight is x = A − BF. Require A ≥ 1 and A/B within ±0.10 mag of the nominal baseline. Steady unocculted light in r, (A−1)/B, may be as large as the 2018 median flux after allowing that point to brighten by 0.05 mag. Allow arbitrary dilution in g. Flux intervals follow from zero to three quoted errors, plus an additional 0, 0.02 or 0.05 mag per measurement for timing or systematic differences.

For every pair and atmosphere require 0 ≤ x ≤ 1 and

    ∫ min(0, g−λr) ≤ x_g − λ x_r ≤ ∫ max(0, g−λr).

The integrands use the normalized intensity profiles. Take 81 logarithmically spaced positive values of λ between 1/4 and 4 including 1. This gives necessary linear inequalities for the same four parameters A and B in g and r. We allow each inequality separately to choose the most forgiving point in its measurement intervals. Passing is inconclusive. Infeasibility excludes the profile within the adopted errors even with this relaxation. Check all 360 profiles and an outer approximation that can switch profiles for each constraint. Verify on generated masks and compare with attenuation by a selective foreground screen. The result cannot supply a discovery significance or distinguish dust from other changes in light.
