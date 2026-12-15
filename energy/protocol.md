# Can a persistent hot accretion shock power the infrared wave of LHS 1817?

## Test fixed before opening the Swift event lists

The [infrared measurement](../magnetic/findings.md) already gives a minimum isotropic-equivalent spectral modulation scale of 4.71 × 10²¹ W at 16.28 pc from the 2010 W2 and W3 harmonics. [O’Brien et al. (2026)](https://doi.org/10.1093/mnras/stag1195) have already published the combined soft X-ray luminosity assuming coronal emission, the exposure dates, and the absence of conspicuous X-ray flares. This test asks a narrower question using **hard photons** in their two Swift pointings.

Test a steady, visible and lightly absorbed, optically thin accretion shock with bolometric bremsstrahlung luminosity **five times that infrared scale**, i.e. 2.36 × 10²² W. This corresponds, for example, to a 10% conversion of accretion power into the observed infrared modulation and 50% into hot bremsstrahlung, with no geometric enhancement. These are illustrative energy fractions. Use the strong-shock temperature kT = 3 μ m_p GM / (8 R), μ = 0.62, with a fiducial 0.6 solar-mass white dwarf and log g = 8 in cgs. Report the temperature dependence over the published mass range and the limiting ratio of hard-component luminosity to infrared amplitude.

* Use cleaned Swift/XRT photon-counting data from 00036027001 (2006 August 19) and 00036027002 (2025 September 24). Center each aperture on the proper-motion-corrected Gaia position of LHS 1817. No recentering on a hard fluctuation.
* Count grades 0–12 at measured energies 3 to below 8 keV within 20 XRT pixels, about 47 arcsec. Check a 40–80 pixel background annulus and smaller apertures and softer energies for context. Pool the two exposures only for the constant-luminosity hypothesis.
* Use a one-sided 95% Poisson upper limit on the **total** counts in the source region, without subtracting any background or coronal photons. Use the public response matrices, effective areas and exposure maps to estimate expected counts. Show sensitivity to response and throughput uncertainties, and show each visit separately.
* Compare to plausible wind and capture rates without assigning prior probabilities to unknown fields, wind speeds, radiative fractions or beaming. Distinguish the incident luminosity in the observed direction from a true output averaged over direction.

A failed prediction can exclude this persistent hard shock under the stated assumptions. Neither exposure was taken during the 2010 infrared state. The test cannot exclude temporary, occulted, absorbed or efficiently cyclotron-cooled accretion. Dust, a background source and normal stellar coronal activity need not produce such a hard component.
