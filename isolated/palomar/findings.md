# Do isolated ZTF dips appear in TESS at the same instant?

**TESS confirmed none of 14 testable predictions.** Three other predictions had unusable sky-subtracted baselines. All 17 fields had TESS images. Our test was sensitive to some ten-minute events and missed every injected 30-second dip.

![ZTF dips and simultaneous TESS fits for 17 predictions, event rates by image quality, and recovery of injected dips of three durations.](palomar.png)

## One particularly informative disagreement

On 8 May 2024, [prediction 12](outcomes.csv) lost 16.57% of its usual light in a 30-second ZTF exposure. The source, ZTF 847106300000480, was the most unusual of the 17 relative to stars of similar brightness on the same exposure. TESS measured a loss of **0.14% ± 0.64%** for a ten-minute event centered on the same instant. At this position we recovered 191 of 192 artificial ten-minute losses of 12% of the aperture light.

The [Gaia DR3 field](gaia.csv) supports the identification. The closest catalog source is 0.035 arcsec away and the only other source inside 31.5 arcsec is 4.63 magnitudes fainter in the red band. A loss this deep and long in both apertures is a poor explanation for that measurement. The test leaves open a shorter event, a color difference or contamination from another star. The original ground exposure itself carries a warning about image quality.

## What the rejected images contained

We looked near the north ecliptic pole, where TESS often revisits the same stars. The [frozen search](plan.md) asks whether one deep loss on an apparently quiet star predicts a ten-minute loss at the same place and time in TESS. This differs from [recovering known eclipses on different cycles](../../secondlook/flags/findings.md). It is an archival reanalysis.

The [ZTF census](census.csv) started with 2,077,726 catalog light curves in 84 detector quadrants and retained [28,350 distinct directions](sky.csv). Of 720,666 predicted star-exposure pairs, 77,496 lacked a matched detection, 21,184 had clean flags and 3,096 had other flags. Exactly 618,890 had only the image rejection bit set. Of these, 3,759 lacked five comparison stars and 56,649 more failed the local checks. That left 558,482 trials on 27,833 directions across 339 exposures.

| [Flagged images](exposures.csv) | Supported trials | Isolated dips | Isolated brightenings |
| --- | ---: | ---: | ---: |
| Seeing 0.9–3.8 arcsec and limit ≥18 mag | 526,649 | 3 | 3 |
| Other images | 31,833 | 99 | 225 |

Dips had to reach 12% both before and after local normalization and reach five working errors. Two of 104 qualifying dips were on the same source and were dropped. The remaining 102 were concentrated on 17 exposures across six nights. Those 17 exposures also contained 223 of 228 mirrored brightenings. Quiet immediate neighbors can coexist with abnormally noisy photometry elsewhere on the image.

We kept [one primary prediction per exposure](nominations.csv), plus seven weaker diagnostics. In a separate [brightness-matched comparison](context.csv), only three primaries were five robust scatters below their [peers](peers.csv). The catalog errors underestimate the spread on many rejected images. Adding 12%, 25% and 40% losses to already measured flagged points yielded isolated dips in 29.6%, 89.9% and 89.9% respectively, before limiting the number per exposure. This does not model objects that become undetectable.

## The independent prediction

At the 14 supported positions, nearby TESS stars passed the comparison checks. No positive fitted loss reached one working error. The largest score was 0.78 against a threshold of 5. Even its upper rank among same-phase trials was 11.4%, above the required 0.29%. Across 149,169 supported trial times including the predictions, three reached the score threshold for dimming and three for brightening. These windows overlap. Of the seven diagnostic predictions, six had usable timing fits and none reached the threshold. See the [movie manifest](movies.csv) and [individual checks](validation.csv).

| [Duration inserted at 2,688 other times](injections.csv) | 12% loss recovered | 25% loss recovered |
| --- | ---: | ---: |
| 30 seconds | 0 | 0 |
| 200 seconds | 32 (1.2%) | 624 (23.2%) |
| 600 seconds | 1,072 (39.9%) | 1,909 (71.0%) |

The required agreement of two adjacent 200-second exposures strongly penalizes very short losses. TESS and Palomar also viewed the stars from positions separated by 160,000–298,000 km perpendicular to the line of sight. A narrow nearby shadow could cross only one telescope. The measurements do not identify the cause of each ground dip.

## Reproduce the test

See [measurement notes](methods.md) for the controls, timing and selection. From the repository root, the offline checks use the project environment.

```sh
python isolated/palomar/test_aperture.py
python isolated/palomar/verify.py
python isolated/palomar/figure.py
```

The independent verifier recomputes ground triggers from every raw threshold crossing and its comparison stars, checks the selected positions and exposure times, then refits the saved TESS windows. Trial ranks are checked to the precision of the saved score bins. The full injection and census counts require the archive replay below. It used PyArrow 27.0.0 in addition to the project dependencies. Allow roughly 8 GB of transfers. The full images and individual Parquet files need not stay on disk.

```sh
export OPENBLAS_NUM_THREADS=1
python isolated/palomar/inventory.py
python isolated/palomar/ground.py
python isolated/palomar/nominate.py
python isolated/palomar/context.py
python isolated/palomar/neighbors.py
python isolated/palomar/movie.py
python isolated/palomar/outcomes.py
python isolated/palomar/verify.py
python isolated/palomar/figure.py
```

## Data credits

The field check used [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940) from the [ESA archive](https://gea.esac.esa.int/archive/) and [VizieR](https://vizier.idia.ac.za/viz-bin/VizieR?-source=I/355/gaiadr3). TESS full-frame images were obtained from the Mikulski Archive for Space Telescopes at STScI using [TESScut](https://mast.stsci.edu/tesscut/docs/api.html). Funding for the [TESS mission](https://doi.org/10.1117/1.JATIS.1.1.014003) is provided by NASA's Science Mission Directorate. The [spacecraft trajectory](../../footprints/vectors.csv) comes from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) provides ZTF [DR24](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf), with survey processing described by [Masci et al.](https://doi.org/10.1088/1538-3873/aae8ac).

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.
