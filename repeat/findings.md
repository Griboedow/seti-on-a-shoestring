# GJ 1214 b and the missing optical line

**The apparent 6764.762 Å peak disappeared on 73 different nights.** We fixed one wavelength and the entire orbit before downloading those spectra. All 73 measurements contributed. The combined response in the planet's frame was −0.37, with negative sums in both halves. Of 19,999 shuffled velocity assignments, about 63% did at least as well. This result gives us no reason to classify the original fluctuation as emission from the planet.

![The selected optical line in the first two chronological groups of 33 spectra and in 73 observations from other nights](repeat.png)

## Why follow this wavelength?

This was one of five wavelengths [selected from 33 HARPS spectra](https://github.com/Griboedow/seti-on-a-shoestring/commit/2ceebb1). In the next 33, both the wavelength rank and the velocity permutation looked interesting in isolation. After including all 80 planned predictions in the optical survey, the conservative adjusted fraction was 0.602. The full survey uses the [same reduction](../doppler/stack.py). We [published a separate test](https://github.com/Griboedow/seti-on-a-shoestring/blob/e183cff/repeat/protocol.md) using the nights excluded by its original catalog signal-to-noise cut.

| Spectra | Positive nights | Combined score | Wavelength upper rank | Shuffled upper rank |
|---|---:|---:|---:|---:|
| Initial selection | 22/33 | +4.08 | 0.025% | 0.010% |
| Chronological check | 23/33 | +2.54 | 0.753% | 0.730% |
| Lower signal-to-noise, other nights | 37/73 | −0.37 | 67.95% | 63.34% |

Only the initial selection maximized over wavelength. The last row is a new prediction on other nights interleaved with the first two groups, using the same instrument. The time series is **not a sequence of three consecutive epochs**. No decline over time can be inferred from this plot.

## Checks on the extra nights

The [locked index](protocol.md) predicts an observed central wavelength ranging from 6762.43 to 6767.10 Å in the barycentric spectra. The median velocity sweep within an exposure is 7.35 km/s, which we integrated in the filter. The score for the reversed orbit was +0.58. Stellar and observatory frame scores were −0.53 and −1.51. Dropping each night in turn yielded values between −0.64 and +0.005. The two largest observing programmes contributed 28 and 38 spectra with scores of −0.50 and +0.04. [Per-night results](contributions.csv) · [Programme checks](programmes.csv) · [Profiles](comparison.csv) · [Full result](result.json)

We [injected artificial emission](sensitivity.py) into these 73 spectra at 160 unrelated positions. Each test used the nearest fixed grid point, keeping the original observing conditions and the planet's assumed motion. We compared the score to the unmodified wavelength background and shuffled velocities in the modified spectra. The peak is measured relative to the local block-median stellar flux before exposure smearing.

| Peak | 0.2% | 0.5% | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Passed out of 20 | 0 | 0 | 0 | 2 | 10 | 19 | 19 | 19 |

The test missed half of the 5% injections and most weaker lines. At 20% and 50%, one injection per group lacked a usable reference-frame comparison. The [injection results](injections.csv) average over the selected spectral range. Sensitivity can differ at 6764.762 Å. An intermittent or substantially weaker line remains possible.

## Reproduction

Run `python sample_repeat.py`, `python acquire.py`, `python one.py`, `python sensitivity.py` and `python figure.py`. The figure also needs the original [HARPS analysis](../doppler/protocol.md) stacks for GJ 1214 b. The [manifest](manifest.csv) lists ESO identifiers, checksums and observing programmes. Based on observations collected at the European Southern Observatory under programmes 1102.C-0339(A), 183.C-0437(A), 198.C-0838(A) and 283.C-5022(A), retrieved from the [ESO Science Archive](https://archive.eso.org/).
