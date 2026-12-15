# LHS 1817 has an unusually steep infrared rise

Beyond 4.80 μm the normalized flux rose **3.54% in DR1 and 4.02% in QR3**. None of [85 new stars](comparison.csv) reached either value. We [chose the split](protocol.md) after seeing both releases.

![Release, season and aperture comparisons](edge.png)

- **Sampling matters.** Of [92 eligible seasons](seasons.csv), two exceeded 4%. Both fell below 1% in their other season. Among 22 stars with two seasons, none exceeded 1.65% twice. LHS 1817 gave 1.91%, 5.41% and 4.02%.
- **Extraction matters.** [Direct pixel sums](aperture_summary.csv) gave DR1 +2.74%, above 80 comparisons. A wider aperture gave +2.44%, below two of 76. Only three red QR3 measurements survived. The [bright surroundings](aperture.md) warrant caution.
- **CO failed to predict the ranking.** [Thirteen spectra](chemistry.csv) gave ρ = 0.011, [p = 0.495](association.csv). The [expected effect](../chemistry/protocol.md) was small.

The cause remains open. Run `sample.py`, `observe.py`, `compare.py`, `link.py`, `aperture.py` and `figure.py` after the [reference study](../colour/findings.md). [Image credits](../colour/findings.md) · [Diagnostics](checks.md)
