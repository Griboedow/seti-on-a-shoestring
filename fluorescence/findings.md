# Could we see a world convert a stellar UV flash to visible light?

**TESS could not have seen planetary fluorescence at this scale.** Even one visible photon per intercepted far-UV photon gives less than 0.05 detected photon per planet in a perfect 10 cm aperture. The actual scatter is about 7,040 electrons. A second difficulty affects even giant telescopes. A surface flare facing us can be hidden from the planet when we see the largest illuminated area of that planet.

![TESS impulse flag on a published flare and loss of planetary signal when a bright patch on the star faces Earth](geometry.png)

## Measured flash

[MacGregor et al.](https://arxiv.org/abs/2104.09519) observed a flare on Proxima Centauri on 1 May 2019 with Hubble, ALMA and other instruments. The published far-UV energy was about 10^30.3 erg. The optical flare is known. In the [archived TESS samples](nearby.csv) the highest uncorrected aperture flux within three minutes was **0.913% above baseline** at cadence 271757. Corrected flux gave 0.853%. The sample remains in the file with the [impulse flag](https://archive.stsci.edu/missions/tess/doc/TESS_Instrument_Handbook_v0.1.pdf) 512. Using only zero quality, the larger of the two remaining samples gave 0.112%. This motivated a [separate comparison with 20 s photometry](../quality512/findings.md).

The [reference interval](photometry.csv) contained 1,408 samples with 1,404 adjacent pairs. Scatter from differences was 74.1 electrons/s against a median formal error of 42.0. We used the nominal 95.04 s of accepted integrations per two-minute record. A flash could also lose light to onboard clipping.

## Optimistic photon budget

The [calculation](plan.md) uses the flare's measured UV energy and a Lambertian dayside. For a full planet, multiply the UV photon fluence at Earth by (2/3)(radius / orbital distance)². The factor 2/3 follows from integrating incidence and projected area over the disk. Take 171 nm to maximize the available number of UV photons. Use 1.30119 pc, circular radii of 0.04848 and 0.02881 au, and **assumed** planet radii of 0.0913 and 0.0618 Jupiter radii for b and d. Neither planet is known to have such a surface. See the [underlying records](../echoes/planet_delays.csv).

| Model | Proxima b | Proxima d |
|---|---:|---:|
| Full-phase photons per square meter at unit yield | 4.58 | 5.94 |
| Photons in a perfect 10 cm pupil | 0.036 | 0.047 |
| Ten times the UV energy, twice the radius, all energy converted at 650 nm | 5.47 | 7.09 |

Even that last case gives just 0.10% of the measured scatter for d. The prediction of less than 1% holds. [All variants](tess_budget.csv)

## Which side of the star flared?

For phase angle α measured at the planet, the extra path is a(1 + cos α) and the sky separation is a sin α / distance. At full phase, α = 0. A patch at the center of the star's disk as seen from Earth illuminates the planet in proportion to max(0, −cos α). The [patch calculation](visibility_plan.md) also samples other surface positions visible to us and scales each to the same observed flash. [Visibility and photon fluence](geometry.csv)

With 20% detection at 650 nm we require separation ≥2 wavelengths divided by telescope diameter and a delay ≥10 seconds. These are geometric optima across hypothetical orbits, with no known position assumed at the flare time.

| Planet and illumination | Best angle for 39 m | Delay | Separation | Photons at unit yield | At 10% |
|---|---:|---:|---:|---:|---:|
| b, same fluence in both directions | 10.6° | 48.0 s | 6.88 mas | 1,076 | 108 |
| b, central patch | 113.2° | 14.7 s | 34.2 mas | 63 | 6.3 |
| d, same fluence in both directions | 18.1° | 28.0 s | 6.88 mas | 1,354 | 135 |
| d, central patch | 107.7° | 10.0 s | 21.1 mas | 78 | 7.8 |

A 6 m mirror fails the angular cut for both planets. At 8 m, b can just reach 26 photons for equal illumination but only 2.7 for a central patch. In the shot-noise limit 25 counts are needed for signal-to-noise five even with **no** background. At 39 m, b with a central patch and unit yield allows only 96 background counts. Scaling the TESS rate by collecting area gives an illustrative leakage fraction below 4.6 × 10⁻¹⁰ in ten seconds. Real spectral bands and throughput differ. A broader time window, terrestrial sky emission and residual starlight can cost much more. [Telescope grid](resolved.csv)

An extended flare need not resemble a surface patch. UV may be absorbed high in an atmosphere, and fluorescence can arise in nonliving matter. These are constraints on how to observe the proposed effect. They give no evidence for or against life.

## Reproduction

In the [project environment](../requirements.txt) run `python retrieve.py`, `python photons.py`, `python verify.py`, then `python plot.py`. Verification includes independent disk integration and consistency checks on the saved measurements and photon counts.
