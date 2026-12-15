# Geometry and the evidence for separate paths

## What the recordings resolve

[Mahajan & van Kerkwijk](https://arxiv.org/abs/2305.13274) reconstructed a time-varying propagation response from giant pulses. Their [public voltage snippets](https://doi.org/10.5281/zenodo.7901384) are from Arecibo. The [local receiver](../parallel_reference/protocol.md) used 3.125 MHz complex bands at 327 and 352 MHz with 320 ns sample spacing. It placed the approximate origin 400 μs into each snippet. The prompt gate spans 0–160 μs and the delayed gate 448–608 μs. Differences between samples in those windows range from about 288 to 608 μs. **528 μs is the midpoint of the later gate relative to the adopted origin**, without a claim that it is the delay of a particular ray.

The receiver can time resolve the field from a short impulse. One station cannot determine both angular coordinates from a delay. Two polarization hands and two frequency bands share one location. In the following examples the two components refer to an idealized pair of paths.

## One screen and a direct reference

Let $D$ be the source distance, $xD$ the distance from the observer to the screen, $R=Dx(1-x)$, and $q$ the transverse offset of a ray from the undeflected line at that screen. Expand both propagation lengths to second order in angle. The result is equivalent to the differential phase model in [Sprenger et al., Eqs. 2.3–2.6](https://arxiv.org/abs/2008.09443).

$$
c\tau_g = \frac{q^2}{2xD} + \frac{q^2}{2(1-x)D}
        = \frac{q^2}{2R}, \qquad
\theta_o=\frac{q}{xD}, \qquad \theta_s=\frac{q}{(1-x)D}.
$$

Angles describe arrival at the observer and departure from the source respectively. The deflection at the screen is their sum. For fixed geometric delay the largest possible $q$ is $\sqrt{c\tau_gD/2}$ at $x=1/2$. For 608 μs at 2.9 kpc this is 19.09 AU. There is no positive lower bound without a screen location. The paraxial formula breaks down arbitrarily close to either endpoint.

[Ding et al., Tables 5 and 6](https://arxiv.org/abs/2212.06351) give two astrometric estimates for J1939+2134. The VLBI result without timing proper-motion priors has parallax $0.384^{+0.048}_{-0.046}$ mas. Their timing-constrained result gives $0.35\pm0.03$ mas and $D=2.9^{+0.3}_{-0.2}$ kpc. We use 2.9 kpc with a 2.6–3.2 kpc sensitivity grid, which also brackets the simple reciprocal of the first estimate.

[Wen et al., Table 2 and the definition of s](https://doi.org/10.3847/1538-4357/ae0452) fit annual changes of arc curvature over 24 FAST epochs at 1250 MHz. Their anisotropic fit gives $s=0.945$ **measured from the pulsar**, so here $x=1-s=0.055$, about 160 pc from Earth at the adopted distance. Their isotropic fit gives $s=0.948$. These are model fits to intensity scintillation. Associating that screen with the 327 MHz gate would require additional evidence. The two other rows illustrate alternative geometries.

| Screen fraction from Earth | Offset over 448–608 μs (AU) | Arrival / departure angle at 528 μs (mas) | Fresnel radius (km) | Observer / source displacement for 1 rad (km) |
|---:|---:|---:|---:|---:|
| 0.055 | 7.47–8.70 | 50.85 / 2.96 | 823,793 | 592 / 10,169 |
| 0.500 | 16.39–19.09 | 12.27 / 12.27 | 1,806,720 | 2,453 / 2,453 |
| 0.945 | 7.47–8.70 | 2.96 / 50.85 | 823,793 | 10,169 / 592 |

### Where the inversion fails

* For a direct reference, define $g=\tau_g/\tau_{\rm obs}$. Relative to the table, offsets and angles scale as $\sqrt g$ at fixed distance. If the differential plasma group delay is nonnegative, $0\le g\le1$. At $g=0.1$ the offsets and angles fall to 31.6% and the phase baselines grow by a factor of 3.16. For a fixed column difference a pure cold-plasma delay would change by the factor $(327/352)^2$ across the two band centers. The paths can also change with frequency. A negative *difference* of electron columns permits $g>1$. Phase and group delays in dispersive plasma must be distinguished. See [Er et al.](https://arxiv.org/abs/2001.02100).
* For **two scattered rays** the differential geometric delay depends on $|q_2|^2-|q_1|^2$, whereas spatial separation depends on $|\mathbf q_2-\mathbf q_1|$. Even with a common screen, pure geometry and an exact undeflected zero, the finite windows allow separations from $q(448)-q(160)$ to $q(608)+q(160)$ in μs notation. These span 3.01–13.17 AU in the foreground case or 6.59–28.88 AU at midpoint. An uncertain zero, several screens or a blend of angles defeats those particular bounds.

## Spatial, angular and temporal selectivity

At distance $z$ along the undeflected line starting at Earth, the center-to-center split is $q\min[z/(xD),(D-z)/((1-x)D)]$. It vanishes at both endpoints. For the foreground example at 528 μs it is 36.9 km at 1 AU from Earth and 2.15 km at 1 AU from the source.

* **At the screen.** With $\lambda=c/\nu$, the Fresnel convention $r_F=\sqrt{\lambda R/(2\pi)}$ gives relative geometric phase $q^2/(2r_F^2)$. The first Fresnel zone radius is $\sqrt{2\pi}\,r_F$. At 327 MHz and 528 μs, $q/r_F=\sqrt{4\pi\nu\tau_g}=1,473$. A localized perturbation can distinguish the neighborhoods of these two idealized rays. A full delay gate can include many widely spaced patches, even on opposite sides of the line of sight.
* **Near either end.** Over a short distance $L$ compared with the relevant propagation leg, compare $L\theta$ with a transverse Fresnel scale $\sqrt{\lambda L/(2\pi)}$. Equality gives $L_*=\lambda/(2\pi\theta^2)$. For the foreground example these scales are about 16 AU from Earth and 4,737 AU from the pulsar. For the midpoint example both are 276 AU. These are diffraction scales for a local perturbation, without knowledge of the actual image widths, scattering strength or interference pattern. They are not hard spatial boundaries.
* **At an endpoint.** Displacing a source or receiver by projected distance $B$ changes the pair phase by $2\pi B\theta/\lambda$. The last table column is for one radian. A full fringe or the usual $\lambda/\theta$ aperture scale is $2\pi$ times larger. A perpendicular baseline gives zero leverage. A source extended across many projected phase scales can wash out interference when incoherent elements are summed. For perspective, a 1.56 ms spin period gives a light cylinder radius $cP/(2\pi)$ of 74 km. The actual emission extent is not measured by this calculation.
* **In frequency and time.** One radian is 14.6 cm of differential path at 327 MHz. For a single pair with differential delay 528 μs the phase changes by one radian over 301 Hz. Rectangular averaging of the uncompensated cross term reaches its first null at 1.894 kHz. A complex 3.125 MHz baseband preserves the delay information. Averaging the power across it would suppress that fringe. At fixed differential Doppler $f_D$, the one-radian interval is $1/(2\pi |f_D|)$. Known drift can be tracked, and this phase winding differs from random decorrelation.
* **What actually transferred.** The Arecibo paper reports an overall scintillation timescale around 70 s. In the [template-age measurements](../reference_age/README.md), at ages of at least 30 s, a fixed calibration gave the predicted relative sign on 334/744 pulses, compared with 618/744 for renewed calibration on the same pulses. These counts do not measure a universal lifetime or isolate one ray.

A common multiplicative phase at emission cancels in the prompt-conjugate tail product. A time gate downstream can isolate nonoverlapping arrivals of a transient, affecting everything in that gate. Selecting just one path when fields overlap requires additional directional, spatial or waveform information. An independently emitted delayed signal is another physical model. No intervention was observed here.

## What another station really measured

[Fadeev et al., Table 1, Eq. 11 and Fig. 7](https://radioastron.ru/radioastron/publications/articles/Fadeev_2025_AR_69_834.pdf) observed this pulsar on 2012 October 22 with RadioAstron and eight ground stations, including Arecibo, over 1644–1676 MHz. On the Arecibo–space baseline visibility fell with increasing projected length. They fit a **0.32 mas scattering-disk width** along the baseline. Their fit text gives ±0.03 mas, the conclusion ±0.05 mas. At 1660 MHz a 27,000 km projected baseline would span 1.46 radians across that width. This describes angular leverage on a distribution, without identifying two rays. They also report two scattering times, about 110 and 750 ns. Neither the epoch nor band matches the Arecibo giant-pulse observations. We found no simultaneous second-station phase in the public snippets. A delay-resolved cross spectrum from separated sites at the same epoch and frequency would supply the missing spatial observable, as in [Baker et al.](https://arxiv.org/abs/2212.01417).

## A separate test with observed delay drift

[Mahajan & van Kerkwijk, Table 1 and §6](https://arxiv.org/abs/2305.13274) fitted centroids in the delay–Doppler plane. These measurements belong **only to the far feature**. Their quoted rates use $f_D/\nu$ under the geometric convention. The authors already showed that the integrated rate is consistent with the total change in delay.

| MJD | Delay (ms) | Rate (μs/day) | One radian at 327 MHz (s) |
|---:|---:|---:|---:|
| 58245.38 | 2.422 ± 0.004 | 4.15 ± 0.01 | 10.13 |
| 58298.24 | 2.650 ± 0.016 | 4.75 ± 0.02 | 8.85 |

Our [predefined check](protocol.md) asks whether **the change in projected speed** is possible. Assume the same radial axis on both dates, one fixed geometric image moving with the screen, a direct reference, and constant source and screen velocities in a barycentric frame. In screen coordinates the line of sight follows $(1-x)\mathbf r_o+x\mathbf r_s$. The inferred absolute radial speed is

$$
u_i=\sqrt{\frac{cDx(1-x)}{2\tau_i}}\,|\dot{\tau}_i|.
$$

Only the observer can change the relative velocity in this model. The reverse triangle inequality allows even a sign reversal. With $\Delta V$ an upper bound on the observer's sky-plane velocity change, a necessary condition is $|u_2-u_1|\le(1-x)\Delta V$. Put $A=|u_2-u_1|/\sqrt{x(1-x)}$. Then $x\le[1+(A/\Delta V)^2]^{-1}$.

We use the printed MJDs as UTC, the Table 5 position from Ding et al. and Astropy's built-in Earth ephemeris. Projecting the barycentric velocity difference perpendicular to the pulsar gives 22.451 km/s. Adding 1 km/s covers opposite rotational velocities at the telescope and rounding of the epochs. The central $A$ is 10.652 km/s.

| Screen fraction from Earth | Required change (km/s) | Maximum allowed (km/s) | Necessary condition |
|---:|---:|---:|---|
| 0.055 | 2.43 | 22.16 | Satisfied |
| 0.500 | 5.33 | 11.73 | Satisfied |
| 0.945 | 2.43 | 1.29 | Fails |

The resulting ceiling is **0.829**. Taking all 16 corners of the four reported error ranges at each of three distances gives ceilings of 0.778–0.874 at one quoted error and 0.741–0.902 at twice that error. These ranges carry no statistical coverage guarantee. The position and time evolution of the image have additional constraints, so a pass alone cannot establish compatibility.

A moving two-dimensional offset changes the radial projection even at constant speed. Changing weights of unresolved paths can move the centroid, as the original paper notes for its weak frequency dependence. A dispersive phase gradient, multiple screens, a changing reference, or acceleration of the structure also invalidate the inference. The far-feature bound cannot be applied to the near gate.
