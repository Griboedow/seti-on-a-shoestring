# Can an orbital change predict a second clock?

27 December 2026. **Prior-work and feasibility review.** No validation observations were opened.

## One impulse, two clocks

**Could a sudden change in the orbit of PSR J1909−3744 predict a change in its apparent spin frequency at another observatory?** A pulsar and its white dwarf companion offer two clocks in one system. An impulse to the companion changes both their orbital period and the speed of the pair relative to Earth.

[Binary kicks](https://arxiv.org/abs/0905.2362) and [directed thrust in evaporating binaries](https://arxiv.org/abs/2411.05038) have precedents. [B1259−63](https://arxiv.org/abs/astro-ph/0403612) had projected orbit changes and a separately fitted spin glitch. [Liu et al.](https://arxiv.org/abs/2009.12544) studied secular drift in J1909−3744. [Skydex](https://github.com/macrogrants/skydex/blob/7348e4bc2c620949f99f571c6ccecbaf8e8b8701/findings/pulsar-jerk-constant-xi-audit.md) studied cluster pulsar jerks. A [public NANOGrav search](https://doi.org/10.5281/zenodo.25159356) tested signals including chirps and pulse trains. [Our radio test](../radiofront/bands/plan.md) cancels common delays by comparing frequency bands. The specific relation below remains open in these sources.

Consider one external tangential impulse to the companion alone at a pulsar ascending node, with negligible mass change. At this node the pulsar recedes. For a circular orbit let `u` be the velocity increment along the companion’s motion divided by the relative orbital speed. To first order the semimajor axis of the relative orbit changes by `Δa/a ≈ 2u` and the intrinsic period by `q = ΔP/P ≈ 3u`. The binary recoils toward us for positive `u`. Projecting the companion's momentum change onto the line of sight gives

    orbit-averaged Δν/ν ≈ +(2πx/P) q/3

where `x` is the pulsar's projected semimajor axis in light seconds. The mass ratio cancels because the companion’s mass fraction equals the ratio of the pulsar’s orbital radius to the separation. The instantaneous pulsar velocity stays continuous. A full timing fit must evolve the changed orbit and center of mass together.

With [P = 1.53345 days and x = 1.898 s](../radiofront/shadow/elements.csv), `q = 10⁻¹⁰` predicts a fractional frequency step of 3 × 10⁻¹⁵. Over three years the accumulated time shift is 284 ns and the orbital timing envelope reaches 852 ns **before refitting**. Liu's masses imply an orbital energy change of about 6 × 10²⁹ J.

- **Proposed reanalysis.** Use the [NANOGrav 15-year](https://doi.org/10.5281/zenodo.16051178) narrowband arrivals for [Green Bank and the VLA](https://arxiv.org/abs/2306.16217) with release cuts. Exclude the overlapping GBT-only file. Rank ascending nodes by the orbital signature alone, fitting a free common slope break. Freeze epoch and signed size.
- **Validation.** [Parkes DR3](https://arxiv.org/abs/2306.16230) lists 1,847 observations over 18.08 years (CSIRO collections [1](https://doi.org/10.25919/w0nw-jt05) and [2](https://doi.org/10.25919/23wj-1d69)). Require both the orbital change and the predicted common slope in overlapping years. Reject the model if a sufficiently sensitive independent fit excludes the signed prediction. Before opening Parkes, simulate both null and injected data through the full scan and refit with red noise, dispersion and instrument offsets. Stop if the fitted timing model absorbs the predicted step.
- **Mimics.** Test whether a spin glitch leaks into the fitted orbit under sparse sampling. Check [pulse mode changes](https://arxiv.org/abs/2112.00897) and use other pulsars to exclude shared clock errors. A genuine natural impulse to the companion could pass every timing test. Timing alone cannot establish intent.

## Alternatives to hold or skip

| Prediction | Closest work and decision |
|---|---|
| Two pulsating stars each return an echo of the other's modes. | [Murphy et al., Table 3](https://arxiv.org/abs/1712.00022) measured opposite direct delays in KIC 2571868. For separation `a` in the circular limit, the two extra paths give delays of `a/c ± 334.4 s × sin(phase)` whose sum stays constant. Seek weak copies across multiple modes in [Kepler photometry](https://archive.stsci.edu/missions-and-data/kepler), allowing the measured eccentricity. [Our radio reflection model](../radiofront/reflector/plan.md) has one emitter. **Hold** until the prior echo literature and power above ordinary mutual reflection are resolved. |
| A tangential speed increase at a central transit in a circular orbit predicts `ΔD/D ≈ −q/3` in later durations. | [Holczer Table 3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/225/9/table3) includes timing, fractional duration, uncertainties and flags. [Millholland et al.](https://arxiv.org/abs/2106.15589) studied inclination trends. [Our earlier test](../timing/design.md) used timing alone. **Hold** pending prior-work and sensitivity checks. A step of 10⁻⁴ in period shifts a three-hour duration by only 0.36 s. |
| A steady transverse push bends a nearby star's track. | **Skip.** [Huang et al.](https://arxiv.org/abs/2608.16060) already screened 406,984 stars with Gaia DR3 and the NSS acceleration table. |

**Scope.** Searches covered J1909-3744, J1909−3744, J2000 19h09m47.43s −37°44′14.5″, NANOGrav, Parkes, orbital steps, impulses and glitches. We checked the [project results](../RESULTS.md) and [exclusions](../SKIPPED.md). Some arXiv and OpenAlex queries were rate-limited. Crossref title matches alone cannot establish priority.
