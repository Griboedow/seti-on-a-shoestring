# LHS 1817 changed much less in optical light than in the infrared

**In 456 red optical measurements near the two 2010 WISE visits, the modulation at the predicted phase was below 0.3% in both seasons.** At 4.6 μm it had been about 5.7%. A strong, persistent change in the projected area of one photosphere fits these observations poorly. A simple, persistent cool spot with the same geometry should also have shown up strongly in the optical.

The observations were separated by at least eight days. Changes on that timescale remain possible. A binary with an active M dwarf and a white dwarf offers several natural explanations for a changing colour. This comparison does not locate the extra emitter or establish technology.

![Predicted optical variation and measured light in the March and September windows](redlight.png)

## A test at the original epoch

Our [prior infrared analysis](../phase/findings.md) found similar W2 amplitudes six months apart. More recent TESS and [SPHEREx](../binary/findings.md) observations show weaker variability. To check whether the difference came entirely from comparing different years, we identified three [MEarth-North light curves](manifest.csv) for 2MASS 06052936+6049231, also known as LSPM J0605+6049. We [fixed the optical test](https://github.com/Griboedow/seti-on-a-shoestring/commit/87afbed) using the survey index before opening the photometry.

The main comparison uses the [2008–2010 MEarth release](https://lweb.cfa.harvard.edu/MEarth/DR2/2008-2010/index.html) and the [published binary ephemeris](https://arxiv.org/pdf/2004.11225#page=15). We measure the semi-amplitude of a cosine with maximum at phase 0.95 of the 0.30992678-day orbit. The optical fit permits a separate double wave for the known tidal signal, plus independent offsets per night, meridian side and instrument configuration. The optical and infrared filters, sampling and estimators differ.

| Quantity | March 2010 | September 2010 |
|---|---:|---:|
| WISE 4.6 μm semi-amplitude, phase free | 5.80 ± 0.91% | 5.63 ± 0.65% |
| Red optical semi-amplitude at phase 0.95 | +0.02 ± 0.21% | +0.28 ± 0.16% |
| Optical response to an added 5.7% signal | 5.70% | 5.70% |
| Nights with useful phase information | 5 of 6 | 9 of 10 |
| Closest measurement to the WISE interval | 8.48 d later | 8.24 d later |
| Template power retained after removing other terms | 29.8% | 72.8% |
| Largest single night's share of that power | 37.2% | 16.9% |

The ±90 d windows include all available optical points in 2010. The September window contains only observations **after** WISE. Using ±30 d leaves 87 and 306 optical observations with fitted amplitudes of +0.02% and +0.28%. No optical observation was simultaneous with WISE. See [times and coverage](coverage.csv), [nightly contributions](nights.csv) and [the plotted points](points.csv).

The graph removes the same nuisance terms from the optical data and from the infrared prediction. Its x-axis shows the expected optical change if the 5.7% WISE-like variation persisted. The y-axis shows what MEarth measured at those times. Both axes use small changes in log flux, displayed as percentages. The fitted coefficients and uncertainties are based on the actual timestamps. A night is counted as contributing when its share of the remaining template power exceeds 0.01%.

## Smaller optical variations are present

Allowing the optical phase to float gives **1.07% at phase 0.755** in the March window and **0.97% at phase 0.747** in the September window. The optical maximum therefore lies about a fifth of an orbit away from the infrared maximum under this fit. The common ephemeris error in 2010 is about 0.015 cycles. These are exploratory free-phase estimates with uneven sampling. In particular a fixed-phase estimate can be small when other phases are present.

As a check, we measured the same optical quantities in the [later northern archive](https://lweb.cfa.harvard.edu/MEarth/DR11/north2011-2022/index.html). In 2016, telescopes 2 and 6 give 0.38% and 0.39% with respective free maxima at phases 0.750 and 0.740. In 2015 the maxima moved to phases 0.468 and 0.406. Both instruments saw much the same nights, so these are correlated measurements. Annual fits from 2011–2014 lack enough within-night phase information for our test. The [full table](test.csv) marks the unsupported estimates. Their sometimes large coefficients should not be interpreted.

## Robustness and limitations

- We used unflagged, untriggered differential photometry with formal errors below 0.1 mag, capped the inverse variance at a floor of 0.002 in log flux, and fitted the nightly offsets simultaneously. The reported standard errors cluster within a night. They are descriptive, particularly with five useful nights in March. None of the 456 optical points in the main windows failed the cuts.
- Omitting individual nights gives −0.27% to +0.07% in March and +0.23% to +0.42% in September. Moving the assumed maximum from phase 0.90 to 1.00 keeps the fitted amplitude below 0.70% in absolute value in either season.
- The survey-corrected magnitudes give −0.04% and +0.32%. Adding airmass, seeing and common-mode terms to the uncorrected fit gives −0.05% and +0.34%. Downweighting extreme residuals gives +0.03% and +0.31%.
- The injection checks the analysis of the released time series. It cannot reveal any attenuation already introduced by the survey reduction. A more complex combination of spots, wavelength-dependent atmospheric opacity, dilution, a transient event or magnetic emission could change these predictions. The model comparison assumes one variation persisted between each WISE and optical visit.

## Reproduction and credits

Run `python acquire.py`, `python modulation.py` and `python figure.py` from this directory. The archive files and SHA-256 checksums are listed in the [manifest](manifest.csv). The [WISE measurements](../phase/wise.csv) provide the comparison windows. We use public photometry from the [MEarth Project](https://lweb.cfa.harvard.edu/MEarth/DataDR11.html) following the [DR2](https://lweb.cfa.harvard.edu/MEarth/DR2/README.txt) and [DR11](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt) timing and flag conventions.
