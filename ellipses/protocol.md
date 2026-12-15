# Orbit choices frozen before comparison with optical line data

This is a design document for a subsequent search. The only local input from
that search is the original orbit metadata and exposure list in
[orbits.csv](../doppler/orbits.csv) and [selection.csv](../doppler/selection.csv).
The choices below use published timing and stellar radial velocities. No
spectrum, candidate list, line amplitude, significance or search outcome was
used. This is a local design record, without an external timestamp.

1. For GJ 436 b use one template, the [Mukherjee et al. 2025, Table 2](https://arxiv.org/pdf/2502.17418#page=19)
   MIRI eclipse solution with transit priors. Its independent photometric
   phase anchor and well-determined eccentricity are more appropriate than
   inferring a transit phase from noisy stellar RVs. Use the precise
   [Rosenthal et al. 2021](https://doi.org/10.3847/1538-4365/abe23c)
   host mass of 0.441 solar masses and 17.59 m/s for the tiny reflex
   correction. The older orbital solution, different stellar mass and
   RV-only solution are diagnostics only.
2. For K2-18 b use the nominal joint two-planet HARPS and CARMENES
   [Cloutier et al. 2019, Table 3](https://www.aanda.org/articles/aa/pdf/2019/01/aa33995-18.pdf#page=13)
   shape from h = 0.30 and k = −0.05. Use the photometric
   [Benneke et al. 2019](https://arxiv.org/pdf/1909.04642#page=4)
   epoch, converted from BJD UTC to BJD TDB, and period. Adopt the
   [Turtelboom et al. 2026](https://doi.org/10.3847/1538-3881/ae8850)
   host mass of 0.44 solar masses. The one optional secondary template
   uses the [Sarkis et al. 2018, Table 3](https://arxiv.org/pdf/1805.00830#page=14)
   one-planet shape of e = 0.20 and omega = −0.10 radians, keeping the
   same host mass, inclination and photometric clock. Its independent
   hypothesis count must be included if used to search for a peak.
   The original circular approximation is a benchmark, not an additional
   optimized fit. K2-18 b has poorly determined eccentricity.
3. For each template use planet velocity minus star velocity, positive for
   recession. For data in the pair barycenter use the separate planet-only
   option. Include the systemic velocity only when the input wavelength
   frame requires it. Evaluate at header BJD TDB when available. Model
   finite exposure by averaging the shifted **line profile** over uniformly
   spaced or Gauss-Legendre sub-times. A mean velocity alone misses smearing.
4. Check the algebra against transit and secondary eclipse phases,
   numerical position derivatives, and the sign of observed stellar RVs.
   Use published RV values only, with no clipping. Fit instrument offsets,
   a sine and cosine at the published K2-18 c period for K2-18, and an
   unconstrained amplitude of the predetermined stellar template. Use
   published errors with a 2 m/s quadrature floor and report descriptive
   results. This check is not a new inference of the orbit.
5. Keep the existing chronological split. Report deviations from the
   original and updated circular predictions, smearing, and the sensitivity
   to published parameter uncertainties on all selected exposures. Do not
   tune a template on any spectral feature, move its phase, float a speed
   scale, or add a new template on the basis of an apparent line.
   Any later search should repeat every tested template and both signs
   if used for discovery in its null calibration, including the wavelength
   trials and any decision across hosts. A template with a sign or timing
   error must be corrected and recorded before line analysis.

The executable values are in [velocity.py](velocity.py). The measurement
checks and their interpretation are documented in [README.md](README.md).
