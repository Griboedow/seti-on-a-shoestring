# What length scale would Earth's rotation require?

A delay of 44 ns corresponds to about 13 m of path difference. The [MeerKAT dishes](https://arxiv.org/abs/2501.09133) are 13.5 m across. The numerical similarity alone says little. The [earlier geometry calculation](../../chaos/site_geometry/methods.md) used the plane-wave delay B · n / c for two sites. Here we ask a conditional question about a possible time-dependent contaminant. We checked these methods, the source paper and the existing [path-pair literature](https://arxiv.org/abs/astro-ph/0407072). Additional fringe-rate queries returned HTTP 503. All broad-band projections and the quadratic fit are already known. No sidereal fit or estimate of its frequency sensitivity has been evaluated.

Suppose a fixed terrestrial baseline B samples one inertial plane wave relative to a fixed terrestrial reference, or two inertial directions against one another. Assume Earth's rotation gives all the time dependence, with a free constant delay. Neglect precession and Earth orientation changes over half an hour. For x in thousands of seconds relative to the file center and ω = 2π × 1000 / 86164.0905, the delay in ns has the form

    τ = a + b sin(ωx)/ω + 2c [1 − cos(ωx)]/ω².

The equivalent length of the oscillatory part is

    L = 0.299792458 m/ns × √[(b/ω)² + (2c/ω²)²].

The first geometry requires L ≤ |B|, the second L ≤ 2|B|, since the norm of the difference of two unit directions is at most two. Neither bound applies to electronic drift, movable optics or a changing source direction.

* Fit the original [outer-quarter score](motion.md) on V with this exact phase using the original parameter bounds. Report the fit without an additional constraint and with L ≤13.5 m and L ≤27 m. Transfer all three fits to intensity without changing the coefficients and compare squared projection sums. Fit intensity separately as a diagnostic.
* Examine the unconstrained optimum after omitting one of eight contiguous groups of original channels per band at a time, retaining the original preprocessing. Compare the shapes of the quadratic and sidereal curves at identical coefficients for the full file span. This estimates the scale of the degeneracy. No significance threshold or identification of an individual baseline is intended.
