# Moving starlight can drive a varying inner rim, but the amplitude falls short

At LHS 1817 the red dwarf travels enough of the way toward the inner edge of a possible dust ring to heat one side more than the other. We see the inward surface on the far side. A thin cylindrical wall can reproduce much of the **timing** and the mean infrared colors. Its predicted modulation is weaker than WISE measured in 2010. The best joint response in the 0.80 solar-mass example reaches **63% of both observed amplitudes** when the mean colors can vary by one adopted uncertainty scale.

![WISE measurements alongside the two illuminated-wall predictions and a bound on the joint amplitude](rim.png)

This is a physical consistency check of [previously seen fluxes](../phase/findings.md). The [model choices](https://github.com/Griboedow/seti-on-a-shoestring/blob/3231349/rim/protocol.md) were fixed before this calculation. [Bodman & Quillen](https://arxiv.org/abs/1507.03008) explored this mechanism for a circumbinary disk. We apply it to a much cooler and more compact system with a [measured angular orbit](../wobble/findings.md).

## One radius and the actual observation times

For a 0.80 solar-mass white dwarf and 0.27 solar-mass red dwarf, the spectroscopic mass function gives inclination 31.39°. The [stability model](../ring/findings.md) puts the inner edge at 0.02065 AU. We fixed the projected area from the mean W3 excess, allowing for emission in the Ks reference band. Each column gives the fractional first-harmonic semiamplitude of the **combined** light fitted at the actual WISE times.

| Case | March W2 | March W3 | March W4 | September W2 |
|---|---:|---:|---:|---:|
| WISE data | 5.80 ± 0.91% | 11.47 ± 1.26% | 41.98 ± 14.32% | 5.63 ± 0.65% |
| Uniform optically thin grains | 0 | 0 | 0 | 0 |
| Inner wall, one emitting face | 3.72% | 5.88% | 5.43% | 3.58% |
| Inner wall, two emitting faces | 3.12% | 6.45% | 6.18% | 3.00% |
| Single direction, two emitting faces | 4.07% | 8.48% | 8.13% | 3.73% |

The one-face temperatures span 719–1,004 K and require half-height divided by radius of 0.0130. The two-face temperatures span 605–845 K with half-height divided by radius of 0.0185. Their predicted W2 magnitudes are 7.761 and 7.782, close to the observed 7.777. The W4 measurements have the weakest timing evidence and cover only 1.12 days. We draw the principal comparison from W2 and W3. [Tabulated predictions at the inner edge](edge.csv) also include uniform orbital sampling, peak-to-peak changes and fitted phases.

At conjunction the M dwarf is behind the white dwarf. Both wall models are then brightest. The W2 fits peaked a little earlier in both 2010 seasons. A [velocity timing check](../epoch/protocol.md) addresses whether that small phase difference is meaningful.

## Could mixing temperatures resolve the discrepancy?

We allowed arbitrary nonnegative mixtures of 121 radii from one to five times the stability edge, one- and two-face surfaces and a constant contribution from isotropically emitting grains. This relaxes the requirement for a single physical wall. We compared the first Fourier coefficient on a uniform orbit with the central March measurements. For the single-direction variant a fixed angular patch on the far side is always visible with a free area. It experiences the full temperature swing of one location. It is an optimistic comparison, with no mechanism specified to maintain that patch.

For each model we maximized the smaller of the two ratios of predicted to observed W2 and W3 semiamplitude. At any proposed fraction, requiring the cosine coefficient to reach that fraction times the measured semiamplitude times the model mean flux is a linear constraint in the areas. We solved this feasibility problem by bisection. We allowed each combined mean magnitude to move independently inside a box of one, two or three error scales from the [empirical calibration](../ring/inputs.py). This allows combinations that would be unlikely with correlated color errors.

| Mean color allowance | Complete wall, 0.80 solar masses | Complete wall, best of five masses | Single direction, best of five masses |
|---|---:|---:|---:|
| One scale | 63.0% | 67.5% | 86.0% |
| Two scales | 70.8% | 76.2% | 97.1% |
| Three scales | 77.9% | 84.7% | 107.9% |

Dropping the mean W4 constraint made no difference to the best joint ratios at the quoted precision. At one scale and 0.80 solar masses, the best complete-wall mixture gives 3.65% at W2 and 7.22% at W3. Both components sit at the stability edge. Within this model, the far side is heated at nearly the right time and receives an insufficient change in illumination to reproduce both central measurements. [All limits and nonzero components](limits.csv) include single-band and three-band variants. These are conditional bounds on the sampled model, without a statistical exclusion of all dust.

## Calculation

At a point on the rim with cylindrical radius R and offset angle θ from the red dwarf, let a be the star's orbital radius and d its distance to the point. In AU and solar luminosities the incident term is L(R − a cos θ)/d³. We include the white dwarf with its opposite displacement. The grey temperature is 278.3 K times the fourth root of four times the summed incident term divided by the number of radiating faces. The projected weight of the visible face is the positive part of the cosine of its azimuth measured from the far side, times sin(i). A uniform transparent ring integrates over all azimuths and stays constant. The same [passband integrals](../ring/physical.py) are used throughout.

Run `python heat.py`, `python envelope.py` and `python plot.py` from this directory. The [full grid](grid.csv.gz) has 3,025 cases. The code checks the angular convolution against direct sums, reverses the illumination, puts both stars at the center, checks the transparent limit and reconstructs the original WISE amplitudes. Increasing the angular resolution from 512 to 2,048 samples changed the tested rim fluxes by less than 0.003%.

This model does not explain the much weaker signal in 2014–24. Scattered light, patchy or non-grey dust, time-dependent geometry, stars, winds and magnetic emission remain viable in combination. A discrepancy with this one mechanism supplies no evidence for engineering.
