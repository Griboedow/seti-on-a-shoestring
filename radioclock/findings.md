# LHS 1817 can put a steady orbital wave to a short test

**A persistent 3 GHz sinusoid tied to the 2010 infrared peak predicts a rise of at least 6.25 mJy in 3 hours 43 minutes** in each of 12 [example pairs](windows.csv) in 2027. A fading source or a steady remnant of a 2017 flare should not show that rise. This is a forecast. The existence of such a wave remains unknown.

![Minimum radio rise for three timing tolerances, alongside the disk size needed to account for the flux change](forecast.png)

## Two short integrations

Use the same 3 GHz band, flux scale and beam for both visits. Keep each integration within 15 minutes either side of the listed center. For example, on **2027 January 23** the centers are approximately **03:25 and 07:08 UTC**, with the star about 58° and 57° above the horizon at the reference site. The [full list](windows.csv) includes barycentric times and solar elongations. UTC is geocentric and approximate. Recalculate for the site and current time standards before observing.

Compare the later flux density minus the earlier one, including measurement errors in that difference. An upper bound below **4.48 mJy** would miss even our wider error model for the four historical peaks. A rise would need replication on other orbits. Flares can give a large rise by chance and ordinary magnetic structure can rotate into view every orbit.

The [existing survey](../heatfront/radio/findings.md) allows many waves. We used the entire scan for each visit and the [spectroscopic orbit](../epoch/findings.md). For each paired clock draw we found the range of semiamplitudes C for which *some* nonnegative sinusoid intersects all four flux intervals. The constant level cancels in a difference. We minimized C times the difference of the two cosines over the whole allowed interval for each exposure and over the feasible amplitudes. Finally we took the smallest result over compatible draws and dates. [All bounds](bounds.csv)

| Historical peaks and allowances | Compatible draws of 3,996 | ±15 min | ±30 min | ±60 min |
|---|---:|---:|---:|---:|
| Quick Look, four local noise scales + 10% | 3,991 | 6.253 | 5.151 | 2.137 |
| Single Epoch for visits 2–3, same errors | 3,895 | 6.729 | 5.744 | 2.893 |
| Quick Look, five scales + 20% | 3,996 | 4.485 | 3.785 | 1.600 |

Entries are minimum rises in mJy. The ground-only and Gaia-only central clocks separately give at least 6.41 and 6.49 mJy at ±15 minutes under the first error model. These are envelopes over a finite set of clocks, with fixed peak phase and constant amplitude. They have no guaranteed confidence level. Phase drift, a different waveform, variable background, a period alias or a change in state could all break this forecast. Elevations and solar separations are geometric examples. No observation is booked.

## Can the changing part fit on the white dwarf?

This second calculation does **not** require a periodic signal. In the first error model the 2017 peak is at least 8.393 mJy and the 2025 peak at most 2.133 mJy, to rounding. Even after allocating as much steady flux as possible, the change is about 6.26 mJy. At 16.28 pc a uniform disk of radius R with flux density S has Rayleigh–Jeans brightness temperature

    T_b = S c² d² / (2 π k ν² R²).

At 3 GHz and an illustrative ceiling of 10¹² K, the [minimum projected radius](disks.csv) is **42,642 km**. It is still 38,022 km for wider errors. These assume a source with no large relativistic boost, and a representative flux across the band. The [white dwarf radii](../energy/binary.csv) are 4,832–9,461 km. Confining this change to a disk that small would require **2.0–7.8 × 10¹³ K**. Filling the M dwarf disk would need only 4.5 × 10¹⁰ K. Coherent radio emission can exceed the illustrative ceiling. Neither calculation identifies the emitter.

Suppose the [infrared passband coincidence](../magnetic/findings.md) traces a polar field of 4.19–5.28 MG in a centered dipole. The electron cyclotron frequency is about 2.80 MHz per gauss. For 3 GHz at the fundamental or second harmonic the local field would be 1,072 or 536 G. At the pole the field scales as the inverse cube of radius. The outermost [resonance radii](shells.csv) would be 15.8–17.0 or 19.8–21.4 white dwarf radii. They fit inside its Roche lobe. At 10¹² K the required area is 7–31% or 4–20% of a disk filled out to those radii. A thin shell may offer far less projected area. This shows why ruling out a compact surface under a brightness assumption leaves a magnetosphere viable. The field, harmonic identification, active area and radiation mechanism remain unmeasured.

[Prior work and rules](plan.md) · In the project environment run `python forecast.py`, `python area.py`, `python plot.py` and `python verify.py --full`. The last step checks both amplitude endpoints with linear programming on every draw and samples the future windows independently.
