# How bright could the night side be?

**No planet passed an optical energy test in 59 systems.** There is also an identification problem. In all 38 systems where adding a bright night side of 500 parts per million passed, moving that component to a sinusoidal variation of the star gave the same decision. Even the best sampled eclipse would have trouble distinguishing them.

![Kepler-475 b estimates across eight quarters, paired tests on artificial planet and star signals, and the difference in noise units](comparison.png)

## From a measured transit to a photon limit

Take a passive planet radiating away the power it intercepts. Let all of it go to the night side. Give any contributing patch its most favorable viewing angle and whatever temperature helps it most. Under the [blackbody and geometry assumptions](plan.md), the bolometric planet/star flux ratio in our direction cannot exceed (planet radius / orbital radius)². The factor of four over isotropic reradiation allows a surface facing us directly.

For each wavelength the largest fraction of that thermal power in a given spectral interval occurs at hc/(λkT) ≈ 3.92. A nonnegative passband cannot give a ratio higher than the largest monochromatic bound in that band. This gives a deliberately loose ceiling for **any temperature mixture** fitting the available power. A star with strong absorption bands, line emission from the planet, a nonthermal beam, an internal energy source or a changing heat reservoir need not follow these assumptions.

We started from a fixed [115-host checkpoint](inputs.csv) in the Kepler stamp survey. Sixty-three [catalog systems](catalog.csv) allowed the short-period geometry test. We used unflagged stellar light outside primary transits, fitted each usable orbit, and anchored the inferred planetary flux to a model of its disappearance behind the star. The earlier and later windows used the same four detector orientations in different years. They are distinct epochs with recurring systematics.

Among 59 matched stars, 4,264 earlier and 4,164 later cycles survived. The median nominal limit was **36.5 ppm** under a 420–900 nm response. Extending the assumed band to 350–1,050 nm and making the planet larger, the star less massive and its temperature more uncertain raised this to 132.7 ppm. Typical measurement errors were already about 56 ppm in each half. The fit allows negative values as a noise diagnostic.

## Kepler-475 b

No early estimate passed the three-error threshold. We [saved the strongest](forecast.csv) for a diagnostic. In Q2–5 the fitted night flux was **60.4 ± 21.1 ppm**, 2.11 estimated errors above the nominal 15.9 ppm limit and below the 72.8 ppm stress limit. In Q6–9 it fell to **12.5 ± 31.8 ppm**, and two quarters gave negative estimates. The corresponding day flux changed from +25.2 to −7.3 ppm. [Early quarters](early_quarters.csv) · [Later quarters](late_quarters.csv) · [All pairs](pairs.csv)

## Would a brighter source pass?

The simulations add a fixed phase curve to each normalized orbit. Give the day hemisphere half the added night flux. At 100, 500, 2,000 and 10,000 ppm of extra night flux, 5, 38, 54 and 59 systems passed both epochs. At 500 ppm only 24 passed the wider energy envelope. Displacing the eclipse by half a duration reduced the nominal 38 to 29. Moving the phase maximum by 30° left 37. Day-only additions gave zero at all levels. These are optimistic, extremely luminous examples. Realistic surface lighting is far beyond this test. [Recovery](recovery.csv)

## A stellar signal that passes the same test

A synchronously varying star can raise the flux near primary transit without any light from the night hemisphere. The stellar fundamental is almost exactly the fitted night component after removing a constant. The distinguishing term is the small amount of night light the model would remove during secondary eclipse, precisely when almost none is visible.

In the [substitution test](degeneracy_plan.md), we left the fitted day contribution on the planet but replaced all simulated night light by a sinusoid on the **star** with half the peak-to-trough amplitude as its semiamplitude. At 500 ppm all 38 original successes still passed. Moving the stellar longitude by ±45° left 29, and ±90° left zero because we fit a free sine. The planned 90% retention criterion was met. [Paired counts](impostors.csv)

For an idealized diagonal noise model the distinctive waveform at 500 ppm reached only **0.35 noise unit** even in the best system after fitting the other model terms. The median was 0.016. The most favorable system would require about 7,124 ppm of contrast for a norm of five. These are measures of the distance between two templates, conditional on the adopted noise and eclipse shape. They are not detection probabilities. This control assumes a persistent stellar variation at a special phase, without estimating how common it is. [Information by system](information.csv)

## Reproduction

In the [project environment](../requirements.txt) run `python extract.py --restore` then `python score.py`. Repeat extraction with `--restore --late` then run `python score.py --late --simulate`, `python substitute.py`, `python verify.py` and `python plot.py`. The two sets of pixel files use the common cache in `../dropped/scratch/`. The verifier checks geometry by disk integration, a grid of broad and narrow responses, direct and fitted phase amplitudes and the two-epoch counts.
