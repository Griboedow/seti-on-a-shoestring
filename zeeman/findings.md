# A blue companion, unresolved magnetism

The magnetic diagnostic [failed its control test](protocol.md). With 7.26% of Gaia G light from the white dwarf, it ordered [16/20 pairs](power.csv) correctly but classified only 318/592 mixtures correctly (53.7%, required 75%). It ordered [6/10 pairs at ≤5 MG](strength.csv). We made no field estimate for LHS 1817.

The [blue spectrum](observed.csv) gives **7.78%** of G light from a white dwarf. For 7.26% inputs, the middle 68% of [held-out estimates](fractions.csv) spanned 6.21–8.41% across both classes. The weighted residual fell from 8.59 for the mean red star to 2.81 at 7.26% and 2.75 at the best fit. Only 12% of the ordinary DA mixtures fit more closely.

This supports the [photocentre model](../photocentre/findings.md). The [spectral fit](shape.md) shares Gaia observations and the estimate depends on the reference stars.

Run `standards.py`, `get.py`, `diagnostic.py`, then `blue.py --target`.
