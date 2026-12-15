# How often would the search work?

Select 256 binaries by hash before unblinding. Use 0.1%, 0.3%, 1% and 3% of the early median light. Require the correct orientation, both predicted half-durations within one exposure of truth, a place in the first 16 against unmodified competitors and all later checks.

- **Real residuals.** Use the [early geometry](eclipse.py). Draw a random resolvable radius split and orientation, fixed across amplitudes. Add the source outside its occultations. This tests ideal circular steps on real variability. The split can differ from the actual radii.
- **Physical geometry.** Use the observed times and noise with two spherical stars. Set their separation and inclination from the catalogue. Vary period within rounding. Use the same radius split for stellar and point eclipses. Compare circular and catalogue eccentric orbits. Include ordinary binaries without any added source.

Refit from scratch. Report lost coverage, correct timing and end-to-end recovery separately. Recovery counts include failures to fit. No occurrence rate follows from these assumptions.

The main calculation samples the half-duration grid. Repeat with `python power.py --continuous` for uniform times between its endpoints. Also count predictions accurate to one exposure on all four edges throughout the later interval. Check [stellar contacts](contacts.md) separately.
