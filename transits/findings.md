# Do unrelated stars share a repeating pattern of transit depths?

**No match passed the checks.** A pattern at Kepler-718 b and Kepler-961 b looked similar in both halves of the observations. Yet 2,936 of 4,999 control searches found an equal or better match. A second pair that looked promising in the early data failed to predict the later observations.

An identical device at two stars might produce the same sequence of deeper and shallower transits. Counting local orbits could reveal that sequence even when the orbital periods differ. [Wright et al.](https://arxiv.org/abs/1510.04606) discussed signatures in transit depths, and [Breakthrough Listen](https://doi.org/10.3847/1538-3881/acfa6c) searched for individual anomalous transits. We tested the narrower hypothesis that a shared sequence at different stars predicts future transits.

![Two apparent matches and the distribution of maximum scores in the control searches](kepler_check.png)

## What the data show

**Prediction on later observations.** Kepler-543 b and Kepler-435 b ranked first in the early data. The correlation between their filtered 11-orbit profiles was +0.904. At the same alignment, the later profiles had a correlation of −0.756. For each of the ten selected pairs, we compared both early profiles with both later profiles. None had positive correlations in all four comparisons. A conditional random-phase test gave a family-wide p-value of 0.883 for the best minimum correlation among those ten pairs.

**Exploratory search using both halves.** Kepler-718 b and Kepler-961 b have orbital periods of 2.05235 and 16.87729 days. Shifting the second profile by two positions in a seven-orbit cycle produced six correlations ranging from 0.872 to 0.992 among the four profiles. This search used the later observations for selection, so we repeated the entire optimization over pairs and alignments in each control run. At seven orbits, the median control maximum was 0.880 and the observed maximum was 0.872. The random-phase p-value was 0.5874, rising to 0.990 after correction across all five cycle lengths. These frequencies describe the chosen null model. They do not measure the probability of extraterrestrial technology.

**Sensitivity to the depth measurement.** We retrieved 104 [Kepler light curves from MAST](https://stdatu.stsci.edu/missions-and-data/kepler) for six stars, yielding 349,319 usable flux measurements. For three pairs, we remeasured depths over the central 60% of each transit against a local baseline on both sides. For Kepler-718 b and Kepler-961 b the weakest of the six correlations fell to 0.122 in simple aperture photometry (SAP) and 0.150 in corrected photometry (PDC-SAP). The early correlation for Kepler-543 b and Kepler-435 b fell to 0.194 and 0.035, respectively. This check uses the same observations. Both the extraction method and the quality cuts changed, affecting coverage.

**Independent TESS data.** We retrieved [ten two-minute light curves](tess_files.csv) from [MAST's TESS archive](https://archive.stsci.edu/missions-and-data/tess/). For Kepler-718 b, 86 usable transit windows in seven sectors gave a correlation of +0.372 with the mean Kepler template at the original orbit numbering. Two of seven possible cyclic alignments scored at least as well. If the modulation retained its fractional amplitude, its estimated RMS was about 117 parts per million (ppm) of the flux, against a scatter of about 15,870 ppm for individual depths. For Kepler-961 b, only four windows in three sectors were usable, leaving three of seven positions empty. [TESS could neither confirm nor confidently exclude the weak pattern](tess_check.csv). This check covered the selected sectors listed in `tess.py`, with periods and phase fixed from Kepler.

The [NASA planet table](planet_catalog.csv) links Kepler-718 b, Kepler-961 b and Kepler-543 b to the [statistical validation by Morton et al.](https://arxiv.org/abs/1605.02825). Kepler-435 b was also studied with [SOPHIE radial velocities](https://arxiv.org/abs/1501.01486). Ordinary planets account for the transits. Spot crossings, noise and [Kepler's quarterly pixel and aperture changes](https://spacetelescope.github.io/mast_notebooks/notebooks/Kepler/instrumental_noise_3_seasonal_and_detector_effects/instrumental_noise_3_seasonal_and_detector_effects.html) can change their measured depths. We did not identify a unique cause for each fluctuation.

## Data and methods

- We used [Holczer et al. (2016)](https://doi.org/10.3847/0067-0049/225/1/9), [VizieR tables 2 and 3](https://doi.org/10.26093/cds/vizier.22250009) and the [NASA cumulative Kepler Objects of Interest catalog](https://exoplanetarchive.ipac.caltech.edu/docs/PurposeOfKOITable.html). Of 295,187 transit records, 69,914 had depth and duration information for 779 Kepler Objects of Interest (KOIs). We kept 64,121 after removing flagged outliers, overlaps and unreliable or missing measurements.
- The time split was BJD 2,455,690. For each tested cycle length, we required at least three observations of every phase in each half. At least one length qualified for 53,651 transits of 277 KOIs at 266 stars. The cumulative catalog listed 234 confirmed planets, 27 candidates and 16 false positives. We retained the last group to avoid excluding atypical events based on a catalog label alone.
- We chose prime cycle lengths of 7, 11, 13, 17 and 19 orbits to reduce aliases of shorter cycles. Stars had to be more than 0.2 degrees apart with a ratio of longer to shorter orbital period above 1.1. The 726,934 combinations of pairs, lengths and shifts are statistically dependent.
- Within each half, we subtracted the median in 90-day bins containing at least six events, falling back to the half's median in sparse bins. We clipped at five robust standard deviations and removed the mean and first sinusoidal harmonic from the phase averages. A seven-position profile then has only four dimensions, making close matches fairly common.
- The first search ranked pairs by the correlation times the smaller of the two sampling-weighted profile norms. The early data determined the ten disjoint pairs, lengths and phase shifts. For each pair we evaluated all independent rotations of the two later profiles. The original catalog used the full mission, so the time split cannot eliminate every shared preprocessing effect.
- The exploratory score was the minimum of all six correlations between the four profiles. In each of 4,999 control runs we independently rotated every host's later profile, sharing shifts among its KOIs at a given length. The five-length correction used the distribution of the smallest rank-based p-value in each run. This model preserves profile shapes and assumes random relative phases. It does not simulate the physics of spots, dust or the detector.

## Detection limits

We injected a shared two-level 11-orbit sequence at a random relative phase into 120 real pairs with adequate coverage. Recovery required the correct pair, length and phase in the top ten, plus a family-wide p-value below 0.05. Each injection amplitude was scaled to the robust scatter in that star's early depths.

| Injected RMS / early scatter | 0 | 0.25 | 0.5 | 1 | 2 |
|---|---:|---:|---:|---:|---:|
| Recovered out of 120 | 0 | 0 | 10 | 64 | 100 |

Weak modulation was easy to miss. Injections into catalog depths cannot measure losses in the upstream survey or fitting pipeline. Other cycle lengths, changing patterns, one-off events and aperiodic occultations could escape this search.

## Reproduction and sources

Run the following from the `transits` directory in an environment with Python, NumPy, pandas, SciPy, Astropy, Requests and Matplotlib. The reference run used Python 3.14.3. The first command downloads the catalogs. Skip it to reuse existing local copies of `events.tsv.gz`, `timing.tsv.gz` and `koi.csv.gz`. The two photometry scripts fetch missing light curves automatically. Add `--download` to either one to refresh its local sample cache.

```sh
python get_data.py
python search.py
python exhaustive.py
python photometry.py
python tess.py
python injections.py
python checks.py
python plot.py
```

The [catalog manifest](manifest.json) records the source queries, dates and checksums from the reference run on 2026-12-15. Refreshing catalogs updates this manifest. A new VizieR response can have a different timestamp and checksum even when the measurements are unchanged. The [Kepler](mast_files.csv) and [TESS](tess_files.csv) manifests record every source FITS URL and its SHA-256 digest. The [planet query](planet_catalog.url.txt) and [TESS identifier query](tic.url.txt) document the small supporting NASA tables. The numerical search uses the Kepler catalog periods. The TESS target identifiers are fixed in `tess.py`.

Inspect the [early selection](selection.csv), [prediction checks](validation.csv), [exhaustive search](exhaustive.csv), [remeasured depths](reextracted_check.csv), [TESS results](tess_check.csv) and [injection recovery](recovery.csv). The verification script checks the downloaded input hashes and MAST timestamps, compares the optimized scan to brute force on 25 synthetic examples and checks the reported control count. Its final regression check refers to the reference data snapshot.
