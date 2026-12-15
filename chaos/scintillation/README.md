# Can interstellar scattering supply a moving phase reference?

**The arc persisted. Individual fringes were less reliable.** On pulsar B0834+06 one interference fringe at a delay of 119 µs predicted the next 680 seconds to within 0.5° in mean phase. It then weakened below the required contrast. Across two Arecibo pulsars, **0 of 6** early forecasts met the phase and amplitude cuts in both later intervals. No candidate showed a repeating two-state phase axis.

![Measured scintillation power on B0834+06 in the first interval and phase errors for six fixed forecasts in two held-out intervals](scintillation.png)

## What phase survives?

Two copies of the same radiation can interfere. If one path has extra delay τ and differential frequency f, power can contain a ripple proportional to

```text
2 |E₁ E₂| cos[2π (τ Δν + f Δt) + φ].
```

The phase of the complex Fourier coefficient of that ripple measures **relative interference phase** at a chosen time and frequency origin. A sign reversal on one path shifts the ripple by half a turn. A common phase of the original electric field cancels in power detection. Taking the squared magnitude of the Fourier coefficient to make a secondary spectrum also removes the ripple phase. Many path pairs can contribute to one coefficient. We cannot identify a unique delayed copy or recover an absolute emitted phase from these measurements.

## What repeated?

For B0834+06 the [parabola fitted to early power](ridge.csv) had curvature 0.604 s³. Relative to adjacent displaced curves, the geometric mean power ratio was 2.32 and 1.75 in the two later windows. The same procedure on B1937+21 gave 0.74 and 0.86. Ordinary interstellar multipath can preserve the shape even as individual path pairs change.

| Pulsar | Delay (µs) | Doppler magnitude (mHz) | B phase error | C phase error | B and C amplitude / local rms |
|---|---:|---:|---:|---:|---:|
| B0834+06 | 6.87 | 2.99 | −11° | −19° | 1.48, 1.78 |
| B0834+06 | 55.01 | 9.30 | −35° | −124° | 1.73, 2.66 |
| B0834+06 | 119.00 | 14.30 | −0.5° | +42° | 2.53, 1.62 |
| B1937+21 | 12.35 | 1.64 | +53° | +162° | 0.77, 0.55 |
| B1937+21 | 16.86 | 1.28 | −166° | −175° | 0.64, 1.50 |
| B1937+21 | 55.69 | 3.08 | +85° | +104° | 1.35, 2.58 |

The [fixed cuts](protocol.md) require phase error within 45°, amplitude ≥2 times the local rms and ≥2 times the opposite-rate amplitude. Each error is for a whole window's fitted coefficient. It does not bound instantaneous deviations. A [conditional phase comparison](alignment.csv) gave an equal or larger best transferred projection in 431 of 4,095 origin translations, an add-one fraction of 0.105. There is no unusual alignment by that check.

## Could a switch be read?

We tested a steady acquisition pilot followed by ± signs on the same fringe, one per 60 s or 120 s. [Ideal injections](injections.csv) with 30% or 60% power contrast met the sign screen and gave zero errors among 22 and 28 symbols respectively on the two backgrounds at each strength. At 10% the B0834+06 search missed the injected fringe. B1937+21 yielded the correct signs but fell short of the amplitude requirement in both intervals. Neither the steady-fringe nor the static-ripple controls passed the sign screen.

These are deliberately aligned perturbations of measured intensities. They establish no recovery probability for an unknown message. No outcome demonstrates deliberate modulation or chaos. The data resolve submillisecond delays. The [millisecond electric-field search](../drifting_echo/README.md) addresses a different range.

See [data, calculations and offline verification](methods.md).
