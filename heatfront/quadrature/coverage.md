# How little cool surface would work?

At the measured central values, the [dipole example](findings.md#an-ordinary-counterexample) uses nearly the smallest possible mean cool area under its assumptions. Requiring one mean composition across five visits gives a minimum of **35.61% or 44.73%** of the whole sphere in the two blackbody examples. A third patch temperature at 2,800 K brings these to 35.53% or 44.60%. Shifting the assumed wavelength of the double wave by ±5 nm moves the range to about 31–50%.

These numbers are [conditional bounds](coverage.csv) on restricted surface models. Real starspots need not follow a dipole or a Planck spectrum. There is no lower bound here on the surface coverage of LHS 1817 itself.

## Calculation

For each patch type j, use a coverage aⱼ + uⱼ·n on the spherical surface at direction n. The vectors lie in the equatorial plane and may differ between visits. Every local coverage lies between zero and one if

~~~text
|uⱼ| ≤ aⱼ        and        |Σ uⱼ| ≤ 1 − Σ aⱼ.
~~~

The measured cosine and sine of the brightness and their two moment coefficients give four constraints in each visit. Multiplication by the mean light makes all four linear in the unknowns, even when recalculating the velocity signal of the mean spotted star. The [intensity integrals](basis.csv) contain ordinary disk terms weighted by μ dμ and the dipole terms by μ² sin i dμ, with μ the cosine of the viewing angle. The latter follows because the azimuthal average of n is μ times the direction to the observer. The factor 2/3 for isotropic emission is the ratio of these two μ integrals.

For each norm constraint project the vector onto 256 equally spaced directions. Constraining each projection by the radius relaxes the problem, giving a lower bound. Multiply the allowed radii by cos(π/256) for feasible [upper-bound examples](maps.csv). An intermediate direction is then at most π/256 from a tested direction. We check the true norms, the sector-by-sector light and moment predictions and the nesting with a 64-sided calculation. These are numerical bounds subject to the solver tolerances.

[Plan](atmosphere_plan.md) · [Code](coverage.py) · [Offline checks](../verify.py)
