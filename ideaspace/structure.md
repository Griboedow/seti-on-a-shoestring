# Could we see light aimed across a disk?

27 December 2026. **Prior-work and feasibility review.** A source directing light along the plane of a planetary system could be faint from Earth. Dust elsewhere in the system might scatter some of that light toward us. These are three ways to check the geometry. Only papers, public code and archive metadata were inspected. No new sky measurements, detection or priority claim.

## 1. Two rings as a compass

**Start with synthetic polarized images.** Can a single source away from the star predict a change of polarization sign on one dust ring that is absent from the other?

[HD 169142](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B%2Fvsx%2Fvsx%2CIV%2F38%2Ftic%2CI%2F355%2Fgaiadr3&-c=276.12405+-29.78078&-c.rs=5&-out.max=6) is TIC 51077087, Gaia DR3 4048015133392824064 (276.12407°, −29.78054°). VSX flags it as variable (2387612). [Hammond et al.](https://arxiv.org/abs/2302.11302) reported motion of a candidate in the gap. [Lucas et al., §§3–4 and Table 4](https://doi.org/10.3847/1538-3881/ae093c) measured moving features in polarized light. They display the signed cross component of polarization, Uφ, report inconsistent structure across instruments and use it to estimate errors. Their [profile code](https://github.com/mileslucas/HD169142_disk_paper/blob/c59f1a9a9681052eda0c13462ad184b79fd55ac0/src/scripts/extract_azimuthal_profile.py#L89-L96) squares it. Skip finding another moving clump or claiming that any nonzero Uφ is unusual.

### The prediction

Take the reported scales of 20.9, 37.2 and 65.9 au for the inner ring, candidate and outer ring. As a first approximation, put a second illuminator at distance a = 37.2 au on the x axis in a face-on disk. For a grain at radius r and azimuth φ relative to this axis, compare the light scattered perpendicular to each illumination direction. In the single-scattering limit, with equal scattering efficiencies and inverse-square dilution,

```text
d² = r² + a² − 2ar cos φ
Uφ / Qstar = f × 2ar² sin φ (r − a cos φ) / d⁴
```

Here f is the ratio of the two sources' intensities toward the grains, evaluated at equal distance. Qstar is the local tangential component from stellar illumination. An overall sign depends on the Stokes convention. The factor involving twice the polarization angle produces **two extra sign changes on the inner ring at ±55.8°** where cos φ = r/a. On the outer ring this equation has no real solution. Only the two crossings along the source axis remain. A narrow beam that misses these arcs would escape this test.

Use the sky projection of the two illumination vectors for the real disk, inclined by 12.6°. Fix the axis and its uncertainty from published astrometry before measuring Uφ. Freeze a narrow set of allowed scattering heights and fit a single positive strength on the earlier inner ring. Predict the outer sign pattern at that epoch and the rotation on both rings at the later date. A circular orbit at the candidate radius gives about **20° clockwise in 9.19 years**, versus roughly 48° for orbiting inner dust and 9° for outer dust. Wrong sign or motion after demonstrated recovery would reject this model.

### What the archive can actually test

The [ESO raw inventory](https://archive.eso.org/tap_obs/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+%2A+FROM+dbo.raw+WHERE+ra+BETWEEN+276.115+AND+276.133+AND+dec+BETWEEN+-29.79+AND+-29.77+AND+instrument%3D%27SPHERE%27+AND+dp_cat%3D%27SCIENCE%27) lists released SPHERE/IRDIS J-band coronagraphic polarimetry at both dates. Counts are files, before quality or modulation-cycle cuts.

| UTC date | Program | OBJECT | OBJECT,CENTER | OBJECT,FLUX |
|---|---|---:|---:|---:|
| 2015 May 3 | 095.C-0273(A) | 21 | 4 | 1 |
| 2024 July 10 | 113.26P0.002 | 28 | 2 | 2 |

[Hammond et al.](https://arxiv.org/abs/2302.11302) give a J contrast of 0.0000172. This would give peaks of only 0.0022% and 0.0047% of local Qstar if isotropic. **Set that version aside.** An illustrative f = 1% gives 1.25% and 2.73%. But the weaker lobe beyond the inner sign change peaks at just **0.21%**. At 114.87 pc, a center error of one milliarcsecond can leak 1.1% into the inner ring through the doubled polarization angle. An unmodeled 0.2 milliarcsecond error could already mask that weaker lobe. [Multiple scattering](https://arxiv.org/abs/1509.06745) is another known source of Uφ.

For a reanalysis, inject the pattern before modulation and image blurring. Test miscentering, instrumental mixing of Q and U, multiple scattering, static disk structure and rotations at the two dust speeds. Keep only complete modulation cycles with independent center estimates. Stop if the weaker lobe cannot be recovered or if shifted stellar centers reproduce the pattern. [Lucas et al., Table 2](https://doi.org/10.3847/1538-3881/ae093c) list a separate Subaru/VAMPIRES sequence on 2024 July 29. The predicted motion in 19 days is just 0.11°. That instrument could check the signs independently if the source emits in the visible and the noisier data pass injection tests. Even a match could come from a natural accretion source obscured from Earth.

## 2. A second echo starting at AB Aur b

[Hubble GO 17168, WFC3/UVIS F656N](https://doi.org/10.17909/cve2-6v41) already tests whether variations at AB Aur A (HD 31293) reach the candidate. [Bowler et al., Tables 1–2 and §4.6](https://doi.org/10.3847/1538-3881/adb6a1) found no simple correlation. [MUSE spectroscopy](https://doi.org/10.3847/2041-8213/adf7a0) also finds a different Hα profile at the candidate.

Reverse the origin. Could a rapid change at b predict a later arc of brightening in surrounding dust? For separation d from b to the grain and displacement z toward Earth, the extra path is d − z. Use the first orbit targeting b to predict arcs for the next two orbits. Compare against arcs centered on the star and features fixed in detector coordinates. Reject changes that follow the telescope roll or flagged charge traps and cosmic rays (DQ bits 1024 and 4096).

**Cadence and contrast limit this idea.** At epoch E4 the three orbits on b are spaced 1.58 h apart. In the sky plane this gives radii of 11.4 and 22.8 au, only 1.8 and 3.7 native pixels at 155.9 pc. At the second radius, the E4 fluxes measured about 11 hours apart give an illustrative illumination ratio of (6.50 / 8935) × (93 / 22.8)² ≈ 1.2% for grains 93 au from A. The epoch average cannot establish a rapid pulse. The scattering geometry and the extended source make the estimate uncertain. Park until a resolved variable driver and recovery through the image subtraction can both be demonstrated.

## 3. Heat that turns with a binary shadow

[D’Orazi et al.](https://arxiv.org/abs/1811.10621) measured shadows crossing the two rings of V4046 Sgr, including light travel delays. [Casassus et al.](https://arxiv.org/abs/1904.07064) modeled thermal shifts from disk shadows. [Weber et al.](https://arxiv.org/abs/2111.12127) considered a circumplanetary shadow in this system. Skip shadow discovery and generic thermal offsets.

Could a compact **positive** millimeter residual follow the independently timed eclipse shadow through successive sky positions, while nearby dust cools? A converter fed by stored energy is a speculative motivation. Test passive thermal lag, optical depth, a stationary bright clump and changes in interferometer sampling first. Fit those controls at the actual antenna baselines.

The [ALMA inventory](https://almascience.eso.org/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+DISTINCT+target_name%2Cproposal_id%2Cspatial_resolution%2Ct_min%2Ct_max%2Cqa2_passed%2Cdata_rights%2Cobs_release_date%2Ccont_sensitivity_bandwidth%2Cband_list+FROM+ivoa.ObsCore+WHERE+target_name+LIKE+%27V4046%25%27+AND+science_observation%3D%27T%27) includes public, quality-passed Band 6 and Band 7 entries in 2017.1.01167.S and 2021.1.01123.L. At 29 au and 72.4 pc, 0.048″ and 0.098″ resolutions span roughly 7° and 14° of ring azimuth. The 2.4213 d clock moves a shadow by 6.2° per hour. One Band 7 entry spans 27.9 h, nearly a full cycle of the paired shadows. That span need not be continuous. **Defer** until individual scan times and sensitivity establish that the moving pattern could survive. A static map cannot establish timing.

## Search boundary

We checked [earlier results](../RESULTS.md), [known searches](../SKIPPED.md), the [HD 107146 foreground-screen test](../blind/shadow/findings.md), arXiv, OpenAlex, Crossref, public repositories and Zenodo. Searches combined identifiers with polarization, nonazimuthal scattering, illumination, echoes, thermal shadows and phase delays. An arXiv search by ESO program ID returned no result and some later OpenAlex queries were rate-limited. Publication coverage for the 2024 J sequence needs rechecking before reduction. No exact two-ring signed forecast was identified in the sources reviewed. An exact precedent could still exist. Fix any pilot plan before opening science frames.
