# Could a companion return the pulsed energy?

**Six of seven systems need more power than an isotropic pulsar wind delivers to a companion-sized target at face value. None is a secure discrepancy after sensitivity checks.** In a separate calculation the companion's motion washes out almost all of a promptly relayed spin signal. This tests a specific energy route. It gives no evidence for engineering.

## Energy

[Published Fermi-LAT fluxes and orbital parameters](https://arxiv.org/abs/2510.11699v2) were inspected before the [plan](plan.md). The published detections are based on reweighted soft photons. Here we use differences of the **total** 0.1–300 GeV energy fluxes between the two half orbits in Table 4. We take only the pulsar state for J1227. The two statistics need not track one another.

| Pulsar | Available, % of spin-down | Required, % | Required gain | Radius needed / Roche radius | Favorable case, gain |
|---|---:|---:|---:|---:|---:|
| J1124−3653 | 0.50 | 2.51 | 5.01 | 2.21 | 0.12 |
| J1227−4853 | 1.57 | 1.38 | 0.88 | 0.94 | 0 |
| J1946−5403 | 0.38 | 3.24 | 8.46 | 2.87 | 0 |
| J2039−5617 | 1.28 | 5.99 | 4.68 | 2.11 | 0.31 |
| J2215+5135 | 1.48 | 3.81 | 2.57 | 1.58 | 0 |
| J2241−5236 | 0.28 | 1.92 | 6.87 | 2.60 | 0.18 |
| J2339−0533 | 1.63 | 2.07 | 1.27 | 1.12 | 0 |

For a sphere with radius fraction r = R/a of the binary separation, the intercepted fraction is (1 − √(1 − r²))/2. A perpendicular circular disk captures (1 − 1/√(1 + r²))/2. Use the [Eggleton radius](https://doi.org/10.1086/160960) as a scale for the sphere. The lobe is distorted and the companion may underfill it. We solve the binary mass function for companion to pulsar mass ratio q with a 1.4 solar mass pulsar and inclinations from Table 5. For J1946 we adopt 60° and replace the lower limit on power with the apparent timing estimate.

The required fraction is 4πd² times the flux difference divided by the spin-down power. We allow all intercepted energy to emerge in this band during one half of the orbit and none during the other. The gain is required divided by available. A value above unity needs extra interception, a directed wind, beamed emission, energy storage or another power source. Ordinary relativistic shocks and emission close to the pulsar need not obey this bound.

* J1946 has the largest nominal mismatch but a contrast of just 1.3 combined errors. J2241 needs a distance of 0.40 kpc at nominal power versus 1.04 ± 0.05 kpc adopted in Table 2. Its gain stays above six with the low distance alone and above three with twice the apparent timing power alone.
* The favorable column uses the low distance and inclination, 1.2 solar masses, twice the apparent power, and a reduction by 3.05 combined flux errors (one-sided Gaussian tail 0.05/43, truncated at zero). Apparent power uses 4π² I Ṗ/P³ with I = 10⁴⁵ g cm². Add errors in quadrature for this column. Allowing maximally anticorrelated errors instead leaves zero lower contrast in every case. The sample was selected for modulation and flux errors may include shared systematics. These are stress tests.

## Independent optical constraints

The [optical check](optical_plan.md) concerns the companion size and energy scale. There is no confirmed optical fit for J1946 in the LAT study or [SpiderCat](https://arxiv.org/abs/2505.11691). For the next-largest mismatch, J2241, [Draghis et al. Table 3](https://arxiv.org/abs/1908.00992v2) fit a distance of 1.24 kpc, a 0.016 solar mass companion and a substellar radius 66% of the way to L1. The LAT paper already uses their inclination. These optical data do not independently test gamma modulation.

We integrated the apparent solid angle of the Roche surface as seen by the pulsar. A 1.5 solar mass pulsar and synchronous rotation give **0.173%** interception for J2241 versus 0.232% for the full distorted lobe. The [calculated gain](silhouette.csv) is 11.1 at the LAT distance and power, 15.7 at the optical distance and 23.4 replacing the power as well. If the light-curve heating requires the corresponding share of that wind, reserving it leaves a gain of 27.8. The direct-heating light curve fit has χ² = 163 for 62 degrees of freedom. Its uncertainties need not describe systematic errors. A favorable calculation with the larger quoted mass and fill factor, lower photometric distance and the same timing and flux changes as above gives **0.40**.

J1124 illustrates a distance pitfall. Its optical model raises the distance from 1.0 to 2.72 kpc. At that distance and the older, lower spin-down power the gain reaches 150, still 2.90 in the favorable photometric calculation. Draghis et al. already caution that the photometric distance likely runs high. Restoring the LAT distance scale removes that residual tension. Both optical contrasts allow zero in the anticorrelated-error test.

The [surface calculation](optical.py) solves for the transverse radius at fixed distance along the line of centers and maximizes its apparent tangent in each azimuth. If α is the angular radius, the fraction equals the azimuthal mean of (1 − cos α)/2. Doubling Gauss–Legendre order from 12 to 24 within one quadrant changes the fraction by less than 10⁻⁹. We neglect winds, extended shocks, eccentricity and nonsynchronous rotation.

## Loss of the spin clock

Even with abundant energy, a prompt point relay at the companion would have **2.36–4.18 light seconds** of projected motion relative to the pulsar. The spin periods are 1.69–2.88 milliseconds. Folding at the pulsar's timing model would retain **at most 1.32% of the incident spin fundamental amplitude** across these seven nominal geometries. This is a calculated transfer for a circular orbit, a steady clock and uniform exposure. The data do not measure that transfer.

Let x and y = x/q be the projected orbital radii of pulsar and companion in seconds. With visibility 1 + m cos(φ − φ₀), |m| ≤ 1, the leading delay −(x + y) cos φ gives maximum transfer √(J₀² + J₁²) at argument 2π(x + y)/P. The path from pulsar to companion has constant travel time. To allow for motion during the correction we solve for the direct emission time minus the relay time, τ = −y cos φ − x cos(φ + Ωτ), where Ω is the orbital angular frequency. Average exp(2πiτ/P) by emission phase, then add the quadrature sum of its sine and cosine projections in absolute value as an upper bound. Doubling 65,536 samples changes this bound by less than 10⁻¹⁰. Rounded ephemerides suffice for illustrating the scale. Narrow flashes, visibility tied to spin, intentional phase adjustments and nonuniform exposure are outside the model.

## Reproduce

Run `python limits.py` and `python optical.py` here with the [repository requirements](../../requirements.txt). [Inputs](inputs.csv) transcribe Tables 2, 4 and 5, with midpoint inclinations for ranges and the J1946 assumptions above. Flux units are 10⁻¹² erg cm⁻² s⁻¹, Ṗ units are 10⁻²⁰ s/s. [Calculations](limits.csv) include single-parameter changes, the leading transfer and the retarded-time bound. The [optical inputs](optical.csv) convert masses to solar units and powers to 10³³ erg/s. All LAT measurements come from one study.
