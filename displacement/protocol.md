# Where does the red rise originate?

A blended red source should shift the centre of light at wavelengths above 4.80 μm. The earlier [position test](../binary/findings.md) concerned a single old sky position. [Spectroastrometry](https://arxiv.org/abs/astro-ph/0512093) uses opposite orientations to diagnose instrumental effects. We found no such test of the [rise in LHS 1817](../sodium/findings.md).

1. Transform each existing single-source fit through its own WCS. Compare red minus blue centroids within visits, then weight visits equally. Use the same wavelength and release cuts. Require both colours per contributing visit.
2. Use DR1 to predict the QR3 direction. Score the shorter displacement times the cosine between releases. Repeat in detector coordinates. Report the rank against all eligible M5 controls. Compare separately at opposing orientations. Similar orientations cannot distinguish sky and detector.
3. Inject the measured fractional rise into actual red pixels at the star and at 1″, 3″ and 6″ in eight sky directions. Refit the centroid and flux. Report both recovered displacements and recovered contrast.

This is a diagnostic on known data. Few reference stars or insufficient rotation can make the result inconclusive.
