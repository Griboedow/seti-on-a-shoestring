# π Men c and five lines that kept the wrong time

**All five selected wavelengths still gave positive scores in the later 107 spectra. Shuffling the planet’s velocities among nights worked almost as well or better.** The repeatable structure follows the observatory much more closely than π Men c. A stable pattern in the Earth's atmosphere or the instrument is a plausible explanation. There is no evidence for a line tied to this planet.

![Repeated spectrum at the telescope, rank tests and predicted night-to-night residuals](men.png)

## What repeated?

Our [original search](protocol.md) picked five peaks in the first 106 nights from 72,143 usable wavelength positions. All five fall within 7.3 Å of one another, just beyond the 5863–5965 Å mask. The [wavelengths were published](https://github.com/Griboedow/seti-on-a-shoestring/commit/22542ef) before validation. We kept the mask, the circular velocity track and the five indices unchanged.

| Air wavelength (Å) | Early score | Late score | Late wavelength rank fraction | Late velocity permutation p |
|---:|---:|---:|---:|---:|
| 5969.285 | 6.77 | 3.47 | 0.00176 | 0.438 |
| 5970.440 | 5.88 | 1.97 | 0.02335 | 0.706 |
| 5976.577 | 5.44 | 2.26 | 0.01312 | 0.459 |
| 5972.372 | 5.34 | 1.47 | 0.06189 | 0.653 |
| 5974.146 | 4.91 | 3.05 | 0.00309 | 0.264 |

The first late score is in the top 0.18% of the full wavelength search. Yet 44% of shuffled velocity assignments at that wavelength do at least as well. This is possible when a whole section of the spectrum has an elevated response. The late scores use 94–105 nights each after masking. All five [adjusted results](results/pi_Men_c_late.csv) equal one, with either the original 65 tests or the [extended set of 80](refined.md). The scores are relative filter outputs, without a Gaussian interpretation.

## How we distinguished the frames

First verify the sign of the correction independently. A barycentric spectrum already compensates for the observer's motion. A stationary atmospheric feature therefore moves to larger tabulated wavelengths for positive BERV, the projected barycentric velocity correction. Our [sign control](frame_check.py) translates continuum-subtracted absorption spectra by multiples of BERV and averages the cosine similarities between different nights. It examines 5164–5187 Å and the [atmospheric oxygen band](https://www.aanda.org/articles/aa/pdf/2017/10/aa30814-17.pdf#page=3) at 6867–6888 Å. The oxygen interval is outside the search. No selected peak enters this control.

In **both halves** the most coherent stellar spectrum requires a multiplier of 0.00 and the oxygen spectrum requires +1.00, at 0.02 spacing. BERV spans 14.36 km/s. In the later sample the oxygen similarity is 0.994 with the correct sign, 0.371 for no shift and 0.126 with the opposite sign. These values refer specifically to HD 39091. Stars with fewer usable wavelengths, much smaller BERV spans or strong stellar features inside the oxygen band can give ambiguous results.

We then made a retrospective [prediction of individual nights](men.py) in the suspect region. In each of three frames, build the mean filtered residual from the first 106 spectra. Interpolate that fixed curve at the exact positions each of the five trial lines would visit on later dates. Compare with the observed nightly residual on the trial track without fitting any amplitude. The correlation across nights is 0.62–0.71 for the observatory model, 0.09–0.32 for the star and 0.07–0.22 for the reversed correction. [All per-line comparisons](men_predictions.csv) require valid samples in both the template and the data, hence the small differences from the original sample counts.

Across 5966–5980 Å the [early and late mean spectra](men_spectra.csv) in the observatory frame correlate at 0.989. The window was chosen after seeing the results, and neighbouring wavelengths are correlated. This diagnoses a likely foreground. It supplies neither a new detection statistic nor an identification of individual chemical species.

## Sensitivity and reproduction

Among [injections](results/pi_Men_c_injections.csv) of constant unresolved lines moving on the exact trial orbit, 10 of 20 at 0.2% of the local stellar continuum and 20 of 20 at each tested amplitude from 0.5% upward met the original search criteria. These brightness fractions precede the finite-exposure smearing. The trial assumes a circular orbit, while the [orbital table](orbits.csv) lists eccentricity 0.069. The recovery fractions do not cover a genuinely eccentric sender or changing brightness.

Run `python replay.py "pi Men c" --inject` for the two original tests. Run `python frame_check.py`, `python men.py` and `python men_plot.py` from this directory for the controls and figure. The frame check processes complete host splits only, with a provisional output under `scratch/frames_partial.csv` until the full sample is available.

Based on observations collected at the European Southern Observatory under programmes 072.C-0488(E), 183.C-0972(A), 192.C-0852(A), 0101.C-0829(A), 1102.C-0923(A), 60.A-9700(G), 60.A-9709(G), 1102.C-0923(C) and 106.21TJ.001. Individual [early](results/pi_Men_c_early_nights.csv) and [late](results/pi_Men_c_late_nights.csv) observations can be retrieved from the [ESO Science Archive](https://archive.eso.org/).
