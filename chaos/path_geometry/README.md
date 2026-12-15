# Can the pulsar's delayed paths be addressed separately?

**A receiver can use differential phase. The measurements do not show that a source could control it independently.** The [Arecibo experiment](../parallel_reference/README.md) predicted a projection of the 448–608 μs scattering tail of PSR B1937+21. A single delayed replica performed poorly. A common phase rotation applied at emission also rotates the prompt and cancels in their relative phase.

![Three possible ray geometries with the same delay, and how far the receiver or source would have to move for a one-radian change of phase](geometry.png)

For illustration, take a **direct prompt and one ray delayed geometrically by 528 μs** at a distance of 2.9 kpc. At a thin screen 5.5% of the way from Earth to the pulsar the two rays pass **8.11 AU** apart. Their angles differ by 50.85 milliarcseconds at Earth and only 2.96 at the source. At 327 MHz a one-radian phase difference then spans **592 km at Earth** or **10,169 km at the source** along the projected separation. A mid-path screen gives 17.79 AU and 2,453 km at either end.

Those are conditional scales. The foreground example comes from a [FAST fit at another frequency](https://doi.org/10.3847/1538-4357/ae0452). The absolute delay zero, plasma contribution, number of paths and their directions remain unknown for this tail. A perturbation near a scattering patch could affect only some paths. Flipping the whole recorded window digitally also flips unrelated signals and detector noise.

**An observational check on a different echo.** For the distinct 2.42–2.65 ms feature, the [two published delay and Doppler measurements](https://arxiv.org/abs/2305.13274) limit the screen to the first **82.9%** of the distance from Earth *if* the image follows a fixed axis with constant screen drift and purely geometric delay. Allowing a changing direction or image centroid removes that inference. It gives no location for the 448–608 μs gate.

[Geometry, observations and limits](methods.md) · [Calculation plan](protocol.md) · [Numerical bounds](bounds.json)

Run `python verify.py` offline with NumPy and Astropy. It also checks the [existing calibration counts](../reference_age/age.csv). Regenerate the numbers with `python calculate.py` and the diagram with `python figure.py` using Matplotlib.
