# A phase rotation carried by a burst

**The strongest lead is the short, bright structure of repeating FRB 20220912A.** A differential phase change between right and left circular components rotates linear polarization. Writing $P=Q+iU=L\exp(2i\psi)$, a relative phase change of $2\delta$ rotates the position angle $\psi$ by $\delta$ up to handedness convention. It preserves intensity. A common carrier phase drops out. The model requires a polarized source and selective action on the emerging radiation. Neither access to a separated scattering path nor a predictable carrier is needed.

## Why this sample

The [maser experiment](../polarization_angle/README.md) already used two different OH lines. [Her X-1](https://arxiv.org/abs/2206.07138) shows spin-dependent polarization, but the measured fraction is only about 10% and the published spin profile combines many rotations. The [FRB 121102 search](../polarization_clock/README.md) tested a regular clock and orthogonal states. [Earlier work on FRB 20220912A](../burst_timing/README.md) used arrival times.

[Hewitt et al., §§3.4–3.5 and Fig. 9](https://arxiv.org/abs/2308.12118) reported nearly complete linear polarization, natural angle swings and clusters of 27 and 18 microshots in Nançay bursts B1 and B2. The brightest B2 peak exceeded 2,000 in full-band intensity signal-to-noise. That does not determine the polarization precision of adjacent faint samples. Westerbork independently recorded B2, but the released high-resolution Westerbork data contain only total intensity.

**Distinct follow-up.** Do intensity-defined peaks show signed angle offsets from their local flanks that agree across disjoint frequency channels and recur under a rule frozen on another burst? Each peak supplies an event time. No periodic switch is required. Smooth swings, overlapping components, frequency drift and intrinsic mode changes remain natural alternatives. Only two published forests are available. The 45 marked peaks need not be statistically independent.

## Access and sensitivity

The [release](https://doi.org/10.5281/zenodo.10552561) provides [Nançay data](https://zenodo.org/api/records/10552561/files/nrt_data.tar.gz/content) and [analysis notebooks](https://zenodo.org/api/records/10552561/files/notebooks.tar.gz/content). The 407,434,793-byte archive matched the published MD5 `c45af2cf4a821c67363a55d4832013c9`. Headers of `B1.0p6.rb.npy` through `B3.0p6.rb.npy` give C-order float32 arrays of shape (4, 128, 31250). These are calibrated, dedispersed I, Q, U, V at 16 μs and 4 MHz. The authors' Figure 9 notebook masks leave 102, 93 and 103 channels respectively. Its time origin differs from the Figure 2 intensity filterbanks.

For independent high-S/N peak and flank measurements with equal isotropic Q,U noise, the angle-difference error in radians is approximately $\sqrt{\rho_p^{-2}+\rho_f^{-2}}/2$, using linear-polarization signal-to-noise ratios. With equal precision, a single 5° offset needs about **24.3 per measurement** for three standard errors. At 2° it needs 60.8. Blending, self-noise, multiple comparisons and calibration errors reduce sensitivity.

Multiply peak polarization by the complex conjugate of flank polarization within each channel to cancel static Faraday rotation before combining frequencies. An RM error of 1 rad m⁻² spans 1.70° across 1230–1738 MHz. A DM error of 0.01 pc cm⁻³ spans 13.7 μs, nearly one sample. The authors also warn of residual circular-polarization leakage. This assessment used publications, release code and headers only.
