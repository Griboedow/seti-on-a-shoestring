# Can angular access be inferred from a delayed pulse?

This is a conditional calculation with published data. The delay and Doppler
centroids in Table 1 of [Mahajan & van Kerkwijk](https://arxiv.org/abs/2305.13274)
are already known. There is no blind discovery sample. The authors compared the
integrated delay rate with the change in delay. The [local receiver](../parallel_reference/README.md)
and [template-age study](../reference_age/README.md) measured predictability in
other delay windows. [Link budgets](../signed_echo/limits.md) concern a different
problem. I found no local or published test of the necessary velocity-change
bound below for these two centroids.

## Calculation fixed before evaluation

1. Use 327 MHz and a 2.9 kpc source, with sensitivity to 2.6 and 3.2 kpc.
   Compare observer-to-screen fractions x = 0.055, 0.5 and 0.945. Only the
   first is motivated by the 1250 MHz [FAST fit](https://doi.org/10.3847/1538-4357/ae0452),
   Table 2, where s = 1 − x. Do not assign any of these screens to the Arecibo tail.
   Use [Ding et al.](https://arxiv.org/abs/2212.06351) for direction and distance.
2. With a central undeviated ray, evaluate the geometric offset, angles, Fresnel
   scale and spatial phase scales at 448, 528 and 608 μs, assuming geometric
   fractions 1, 0.5 and 0.1. Show how two noncentral rays and signed differential
   dispersion defeat an unconditional inversion. Check the effect of the finite
   0–160 μs prompt window. Use the differential thin-screen phase from
   [Sprenger et al., §2](https://arxiv.org/abs/2008.09443).
3. **Additional observable check.** For the *separate* 2.4 ms feature, test
   the especially restrictive case of a one-dimensional geometric image
   at constant screen velocity relative to a constant-velocity source. The
   axis of the offset must be the same at both epochs. In screen coordinates,
   with R = Dx(1−x), the change of the magnitude of the signed radial speed
   inferred from the two measured rates must be no greater than the change
   in Earth's projected velocity times (1−x). Use the two Table 1 MJDs, the
   built-in Astropy Earth ephemeris and add 1 km/s to the sky-plane velocity
   difference before projection onto the unknown axis. This margin permits
   opposite telescope rotational velocities and epoch rounding. Solve for
   the largest x allowed by that necessary condition. Repeat over all corners
   of the quoted ±1 and ±2 error boxes on the two delays and two rates, and the
   stated distance cases. These are sensitivity ranges, without a probability
   interpretation. Do not tune the model to rescue a failed check.
4. Contextualize angular and temporal scales with the simultaneous
   [RadioAstron observation](https://doi.org/10.1134/S1063772925702099) at
   another frequency, and the measured local calibration results. Different
   epochs, bands, rays, changing scattering sites, two-dimensional motion,
   phase gradients or a changing prompt centroid can invalidate a common
   one-dimensional interpretation. A passing inequality is insufficient to
   identify a screen. No communication test or emission energy estimate here.
