# Can dust around HD 202410 B mimic a stationary source?

**A source exactly behind B in 2010 would be 1.293″ from B in 2030.** In our nominal calculation, even a one-sided mixture of grains heated by B puts the centroid of the extra 12.8 µm light within **0.314″** of B. Combining three less favorable assumptions raises that limit to **1.275″**, almost erasing the difference. This is a forecast from one WISE visit. No new observation has established that the excess persists.

![The 2010 W3 profile, 2030 position of B, and maximum dust offsets under seven sets of assumptions](forecast.png)

## What to measure

Measure the position of the **excess after subtracting the star**, along with its flux near 12.8 and 22 µm. Under the [plan](plan.md), an exactly aligned background object and the nominal dust limit differ by 0.979″ in 2030, well above the 0.15″ design tolerance. A shift of the original source toward the future star by more than 0.829″ could remove that safety margin. At the [best 2010 W3 position](../../companion/profile.csv), 0.5″ west and 0.5″ south, a fixed object would be 1.613″ away in 2030. The relative fit cost is zero there and 1.84 at B. Among [grid points](../../companion/profile.npz) with cost at most 1.84, the closest to the 2030 star is 0.687″ away. These are uncalibrated costs on the original pixels, with 0.25″ sampling.

An excess that follows B still admits ordinary dust. A persistent source near the old position would favor a background explanation **if the photometry also supports the nominal limits**. Under the combined stress case, the gap is only 0.017″, comparable to B's annual parallax omitted from the [motion forecast](../../companion/positions.csv). The corresponding gap would grow to 0.349″ by 2035 for an exactly aligned background object.

## How far from B could the light originate?

Use the [robust W3 fit](../../companion/robust.csv) and [original photosphere](../../companion/findings.md). This gives 30.5% extra W3 flux. The [updated calibration](../../photosphere/findings.md) gives about 33%. We keep the original normalization to reproduce the published thermal forecasts. We treat the [AllWISE W4 limit](../../twins/allwise.csv) as a ceiling on star plus dust. Its catalog signal-to-noise is only 1.2.

| Allowed emitters | Largest centroid offset | Most flux at radii ≥1.293″ | Least extra flux at 12.8 µm |
|---|---:|---:|---:|
| Grey spheres | 0.00485″ | 0% | 0.640 mJy |
| Also emissivity falling as 1/λ | 0.0363″ | 0% | 0.528 mJy |
| Also emissivity falling as 1/λ² | 0.314″ | 12.5% | 0.418 mJy |

The three columns optimize different [mixtures](mixtures.csv) on the planned 2 K grid. A colder component can sit farther away but costs more W4 flux. In the last family, 98 K grains at 0.497″ contribute 63% of the 12.8 µm light in the largest-offset solution. Hot grains near B supply the balance. A symmetric ring has zero shift. This calculation places all light on the same side to maximize the effect.

[Separate changes](limits.csv) to the last family give 0.232″ at 3,000 K, 0.464″ at 4,000 K, 0.503″ for half the W3 excess and 0.542″ with twice the W4 ceiling. Raising the allowed reprocessed fraction from 10% to 100% leaves 0.314″. The combined case in the figure is **exploratory**. With the hotter star, halved excess and doubled W4 ceiling together, 80.5 K grains at 1.325″ can supply 96% of the 12.8 µm light. That combination illustrates sensitivity, without assigning a probability.

## Model and checks

For emissivity Q, let H(T) be the integral of Q times Planck radiance over frequency. The stellar angular radius θ from photospheric W3 is 0.0238 milliarcseconds at 3,400 K. A spherical grain at T has equilibrium angular separation (θ/2) √[H(T★)/H(T)] in the sky plane. Use the same Q for absorption and emission, a point-like star and the sizes in the [plan](plan.md). The 12.8 µm prediction is monochromatic. The WISE constraints use photon responses integrated against each spectrum.

Normalize each component to the full W3 excess. If its 12.8 µm flux is F, an assigned fraction y of the total 12.8 µm light corresponds to a W3 weight proportional to y/F. The W4 and energy caps become linear inequalities in y after clearing the common denominator. Maximize the weighted radius, outer fraction and inverse total flux separately. [The solver](envelope.py) reconstructs each optimum in W3 weights and checks a dual upper bound over every grid point.

The nominal offset moved by less than 0.0001″ on refinement. The sharp outer-radius threshold is more sensitive. The outer fraction rose to 13.7% at 1 K and 14.0% with 0.1 K sampling over 40–110 K. The limits apply to these grids and emissivities. Features, stochastic heating, external irradiation, optical depth, variability, missing extended flux and spatially varying spectra could break the model. We impose no additional shorter-wavelength constraints, so some allowed hot components may already be too bright.

With the [project environment](../../requirements.txt), run `python envelope.py` here to download three [hash-verified calibrations](../../companion/inputs.json) and rebuild the tables and figure. The grey fluxes agree with the [earlier calculation](../../companion/thermal.csv) within two parts per million. Run `python check.py` offline to check the stored mixtures and 108 thermal integrals by adaptive quadrature.

[Five follow-ups](../README.md) · [Candidate review](../../review/README.md)
