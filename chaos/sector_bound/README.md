# How far can a sector reference be predicted without pilots?

**The latest three raw angles suffice for the best worst-case forecast in the noiseless model.** An arbitrarily long past cannot remove the uncertainty. A small change in the reference can grow by a factor of two each tick and be hidden exactly by changing the unknown fractional state and carrying into the sector labels.

Let the reference in scaled radians be $X=M\alpha$ for $M$ sectors. Suppose its second difference has magnitude at most $C$. The last observed tick is 0. Each entry below multiplies $C$ to give the exact worst-case angular error, capped at $\pi$.

| First tested tick | Sector axis | One-step product | Two-step product |
|---:|---:|---:|---:|
| 1 | 7 | 5 | 18 |
| 2 | 11 | 8 | 28 |
| 4 | 22 | 17 | 57 |
| 8 | 56 | 47 | 151 |

The [proof](proof.md) also solves the case where both speed and curvature are bounded. For instance, a tight speed cap makes it optimal to ignore the older product altogether. One missing tick increases the horizon from 1 to 2. Forecasting products and keeping a continuous label convention are separate requirements.

**Read noise changes the choice of filter.** With four sectors, independent 1° rms read errors and zero curvature bias, the unit-horizon extrapolator gives expected one- and two-step cosines of 0.795 and 0.079. A trailing average trades less noise for more lag. Even with perfect forecasts, a deterministic six-state clock passes the corrected angular dispersion check. See [noise, gaps and regular alternatives](limits.md).

Run `python -B bound.py` for the table and Gaussian examples. Run `python -B verify.py` for the [predeclared checks](protocol.md). The verifier propagates integer-rate paths for 294 bound and horizon combinations, constructs exactly identical past angles with rational arithmetic and checks noise coefficients, gap lifting and regular controls. Only the Python standard library is required. This is a calculation with a known clock and sector count. No astronomical data were used.
