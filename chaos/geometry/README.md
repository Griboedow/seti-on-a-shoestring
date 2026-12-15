# Would dispersion blur a repeated radio envelope?

The [six target stars](limits.csv) lie **6.55–26.73 pc** away by inverse Hipparcos parallax. If an emitter is at one of these stars and sends a common envelope across frequencies, summing power within each 5.86 MHz tile allows much more dispersion than summing the full band at once.

| Frequencies summed without correction | Dispersion measure for a 349.53 µs sweep (pc cm⁻³) |
|---|---:|
| 16 channels centred at 1,420 MHz, for comparison | 20.58 |
| Each of the 32 actual tiles, lowest to highest frequency | 18.36–26.69 |
| All 512 channels together, 1,363.95–1,551.45 MHz | 0.690 |

At the most distant target, HIP 56802, even the lowest tile allows a path-mean electron density of **0.687 cm⁻³** under this timing criterion. Summing the whole band would lower that allowance to **0.0258 cm⁻³**. For scale, [Hotan et al.](https://academic.oup.com/mnras/article/369/3/1502/1233693) report 0.0166 cm⁻³ toward pulsar J0437−4715, a different and longer path. **The electron columns toward these six targets are unknown here.**

One sample is a timing budget. A dispersed copy can still resemble its equally dispersed reference. Intrinsic frequency structure, scattering, stellar plasma, interference and the receiver response can change the match. The [paired-envelope search](../protocol.md) uses individual tiles, and a pointing alone cannot establish the emitter's distance.

## Reproduce the calculation

The [plan](protocol.md) fixes the sample. The first three CSV columns reproduce HIP, Plx and e_Plx from [van Leeuwen's Hipparcos reduction](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/I/311?format=html) via [CDS VizieR](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/311/hip2), queried 2026-12-15. All parallax errors are under 4%. Use 1,000 divided by parallax in mas for nominal distance in pc. The density ceilings scale linearly with parallax and inherit its fractional formal error.

Use the [cold-plasma law, equations 1–3](https://arxiv.org/pdf/astro-ph/0412229#page=1). Divide the sample interval in seconds by K times the difference of inverse squared edge frequencies in MHz, with K = 1/(2.410331 × 10⁻⁴). Divide this dispersion measure by distance for the density ceiling. The [archive grid](../collect.py) supplies channel centres. Outer edges extend another half channel on each side.

Run `python limits.py` to check the saved calculations offline or `python limits.py --fetch` to regenerate the CSV from VizieR with Requests.
