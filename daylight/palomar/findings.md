# Do two dim nights imply two dim days?

**No continuous 48 h loss was established.** We tested whether stars stayed dim between two ground visits with an independent telescope. Five deep Palomar pairs spanned 48–168 h. **Every one had an intervening night back above 95% of normal.** The sole strong pair at shorter spacing was a known eclipsing binary. TESS also saw dimming at all five Palomar visits, with recoveries in between.

![Ground and TESS time series, and recovery of 10 percent dips at three durations](palomar.png)

## Ground search

The [plan](plan.md) predates the red-band selection. We started with 21 [DR24 quadrants](queue.csv) from seven ZTF fields near the north ecliptic pole, previously selected for g-band overlap with TESS. These are new r-band files. All 21 archive MD5 checks passed. Candidate times use [nominal sector windows](sectors.csv) for 56–60 and 73–86. A nearby [MIT two-minute target](https://tess.mit.edu/public/target_lists/2m/) within 0.75° of the quadrant center indicates approximate camera coverage. This does not guarantee a usable pixel, a public ground observation or an uninterrupted TESS time series.

| Selection | Count |
|---|---:|
| DR24 r object records | 704,512 |
| ≥100 clean visits | 65,358 |
| Median r 13.5–16.75 | 19,127 |
| Robust scatter ≤4% | 18,887 |
| Isolated in the same quadrant | 10,063 |
| With supported visits in the selected seasons | 9,993 |
| With a 48–168 h pair bracketed by baseline visits | 9,875 |
| Supported measurements / nights | 1,117,710 / 1,034,078 |
| Eligible time pairs / bracketed pairs | 1,419,386 / 971,585 |

The [per-quadrant counts](coverage.csv) distinguish objects from trials. No two tested positions were within 30 arcsec. A low robust scatter allows deep but uncommon eclipses. Require zero catflags, positive reported uncertainty ≤0.06 mag and no object within 30 arcsec brighter than r + 2.5 among sources with ten good visits. Fainter or missing catalog sources and quadrant boundaries limit this isolation check.

Normalize to each object's full clean median and then to 5–12 nearby quiet comparison stars in the same exposure. Group by undoing the heliocentric timing correction to within 3 s. Reject comparison medians more than 4% from unity or scaled MAD above 4%. Combine source scatter, formal flux error and the comparison median uncertainty in quadrature. Take medians within each integer HMJD night, including the error without a further reduction. Require baseline within 6% on each side inside 20 days and the same nominal sector. Rank by the weaker endpoint score. These are working noise units, with shared weather and correlated source variability.

The [strong-night census](counts.csv) contains 157 dim and 69 bright nights meeting the amplitude and score cuts. We retained [all 305 nightly rows](tails.csv) from the 32 star-sectors with at least two such nights of either sign. Among 18 same-sign pairs in the allowed span, only seven have bracketing baseline support.

The [five interrupted pairs](signals.csv) involved three objects. Both endpoints were down ≥8% and ≥3 errors. The two sign-reversed survivors were brightenings on the same pair of exposures in one quadrant, a warning about shared errors. All six [locked below-threshold predictions](prediction.md) are diagnostics. They cannot change the primary count.

## Adjacent nights

We [locked a supplementary search](adjacent.md) after measuring the blind spot at exactly 48 h. We used 18–42 h endpoint spacing and excluded a 10 arcmin radius around all six earlier predictions. These data overlap the parent search. The counts must not be added. In [8,017 testable directions](short_coverage.csv), one of 57,423 bracketed pairs survived, with no mirrored brightening. [ZTF 825206200007452](short_nominations.csv) dropped 14.44% and 12.77% over 26.3904 h. The weaker endpoint scored 3.16 errors. The two groups of 12 comparisons had median offsets +0.84% and −0.57%. The [five individual visits](peers.csv) were down 9.4–19.4%. In each exposure the 61–63 other supported stars in the same quadrant within 0.30 mag had a median within 0.3% of normal. None was down this much. That weakens a common calibration explanation. The same star has several other losses in [the saved nights](short_nights.csv), including 20.93% seventeen days later. This does not look isolated.

**Known eclipsing binary.** [VSX 389861](https://www.aavso.org/vsx/index.php?view=detail.top&oid=389861) gives CSS_J172553.1+611715 a period of 1.1309082 d. [Gaia DR3 1438998491532127488](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/358/veb&Source=1438998491532127488) has a two-eclipse model at 1.13094 d. [ASAS-SN](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/366/catv2021&GaiaDR3=1438998491532127488) lists J172552.90+611715.4, TIC 219755314, at 1.1309 d. The nightly medians are 0.972 published cycles apart. This timing is consistent with successive eclipses.

**Two days versus individual visits.** TESS sector 56 started too late for the original test. Only two of four required early reference bins were available. We [specified a one-sided diagnostic](edge.md) before obtaining the images. The 38 good six-hour bins from 1–11 days after the second endpoint give a reference of 267.39 electrons per second. Against this reference, seven of eight central bins returned to ≥99% and the median was **2.83% brighter**. The first panel uses this one-sided normalization. Purple diamonds show short simultaneous windows. Two of them overlap. A 10% aperture injection failed the score threshold at this placement (3.42 errors), while 20% passed (8.14 errors). The [one-sided results](edge.csv) cannot replace the original test or exclude smaller superimposed losses.

At the [individual exposure times](visits.md), the [simultaneous observations](visits.csv) tell a different story. Median TESS losses use nine good frames within ±15 min each. The nearest good frame was within 98 seconds each time. The third and fourth ground measurements were 83 seconds apart and share a TESS window.

| Visit | Palomar loss | TESS loss |
|---|---:|---:|
| First night, 1 | 9.4% | 5.0% |
| First night, 2 | 19.4% | 15.0% |
| Second night, 1 | 12.5% | 8.3% |
| Second night, 2 | 12.8% | 8.3% |
| Second night, 3 | 17.6% | 12.8% |

**Position check.** After measuring those short losses, we [fixed the spatial diagnostic](position.md). We compared the 34 distinct in-window frames with corresponding frames six hours earlier and later. Positive half-maximum [difference centroids](position.csv) lie 0.146 and 0.172 pixels from the WCS target on the two nights, 0.172 pixels combined. This is consistent with the ground source. No comparison star met the fixed TESS reference cuts here. Blends remain possible within a 21 arcsec pixel. Gaia lists another variable 15.9 arcsec away, classified as an AGN with RP 20.01 versus the binary’s 14.25. Its catalog red flux is about 0.5% of the binary's, far smaller than the measured losses. That ratio is an approximate guide across passbands.

## Independent images

Time stamps use BTJD in TDB, converting ZTF heliocentric UTC times with the Sun's displacement and recomputing the TESS correction for the source using the spacecraft trajectory. Each [15 × 15 movie](registry.csv) uses the WCS position, 1.5 pixel radius, 3–5 pixel sky annulus and quality zero. A 6 h bin needs 54 good 200 s frames. The 48 h core needs six of eight bins and both 1–5 day flank windows need at least four each. The baseline is the mean of the flank medians and must be positive. The uncertainty uses the larger of empirical flank scatter and median formal precision, including both baseline terms. Time correlations can make the score optimistic.

| Test | ZTF spacing | TESS core loss | Bins back to ≥99% | Interpretation |
|---|---:|---:|---:|---|
| 1 | 71.4 h | — | — | Nonpositive sky-subtracted baseline |
| 2 | 121.8 h | — | — | Nonpositive sky-subtracted baseline |
| 3 | 70.5 h | −0.8% | 8/8 | Catalogued eclipsing binary |
| 4 | 123.0 h | −35.3% | 7/7 | Strong baseline drift, unreliable |
| 5 | 69.6 h | 1.0% | 5/8 | Gaia RS classification |
| 6 | 143.0 h | 2.3% | 3/8 | Known active variable |
| 7 | 26.4 h | — | — | Too few pre-event bins, see one-sided check above |

A negative loss denotes brightening. Require ≥40% of the smaller ground loss, ≥5 working errors, at least six bins down by a quarter of that ground loss, and no return to within 1% of the baseline or brighter. [Measurements](space.csv) include coverage, comparison apertures, longer-span returns and difference-image offsets. No uninterrupted event qualified for localization. The separate short-window position check above tests another duration. Nonpositive extractions are untested. Number 4 has flank medians of 35.7 and 55.9 electrons per second, too different to infer a reliable intrinsic stellar flux. Different passbands, crowding and local background limit all aperture comparisons.

[Gaia DR3 positions](gaia.csv) are within 0.15 arcsec for the six diagnostics. [Catalog matches](variables.csv) use [VSX](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=B/vsx/vsx), [Gaia variability](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/358) and [ASAS-SN](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/366/catv2021). For number 3, ASASSN-V J190930.75+684135.7 has a published 0.841632 d period. The separation is 3.49 such orbits, close to seven cycles of the Gaia half-period solution. Separate eclipses can produce this geometry. Number 6 is ZTF J181814.13+602950.1, a 1.86414 d BY variable in VSX and RS in Gaia. These matches identify ordinary alternatives. An absent catalog match does not establish novelty.

## What could the search recover?

We inserted multiplicative losses in the measured nightly fluxes at eight random starts per object and nominal sector. Both searches use identical starts for shared objects. Each box lies inside the nominal season. Require the candidate endpoints inside the box and baseline points outside it. A sector with no measurements contributes eight misses. Counts are conditional on catalog detection, fixed selection, measured noise, the original same-frame references and reported uncertainties. These simulations cannot model source disappearance or quality rejection.

| Spacing | Duration | Total trials | With pair | With baseline | Recovered 10% | Recovered 20% |
|---|---:|---:|---:|---:|---:|---:|
| 48–168 h | 48 h | 1,529,576 | 0 | 0 | 0 | 0 |
| 48–168 h | 72 h | 1,529,576 | 89,283 | 62,120 | 59,235 | 62,113 |
| 48–168 h | 120 h | 1,529,576 | 369,286 | 263,752 | 253,146 | 263,734 |
| 18–42 h | 48 h | 1,476,528 | 24,479 | 19,247 | 18,866 | 19,247 |
| 18–42 h | 72 h | 1,476,528 | 35,574 | 25,382 | 24,945 | 25,382 |
| 18–42 h | 120 h | 1,476,528 | 56,155 | 30,422 | 30,006 | 30,422 |

The [longer spacing](recovery.csv) has essentially zero chance to put two observations at least 48 h apart inside exactly 48 h. [Short spacing](short_recovery.csv) recovers **1.28%** of random 48 h, 10% losses, rising to **98.0%** once both the pair and baseline exist. Even doubling the loss recovers only 1.30% overall. The main cost is cadence. These are selection efficiencies, not prevalence limits.

For the six original TESS diagnostics, [shifting the entire prediction](translations.csv) by six-hour steps gives 604 overlapping placements per tested depth. The aperture and side windows support 315. At 10% and 20% injected aperture loss, respectively 271 and 279 pass the temporal cuts. Without injection, 23 already pass, all in number 4, whose baseline drifts. The overlapping shifts are not independent. Injections into bins do not test dilution, localization or follow-up completeness.

## Reproduction

From the repository root, `python daylight/palomar/verify.py` independently recomputes all stored pair decisions, aperture support and continuous-loss scores, overlapping TESS injections and image centroids. It checks aggregate ground counts and recovery arithmetic. Full-catalog enumeration and random ground injections require the original archive downloads. [Nightly rows](nights.csv) retain the selected diagnostics and threshold pairs. [Six-hour bins](bins.csv) retain the three time grids and comparison apertures. Bins without any good exposures are omitted.

For the full replay use the project environment including NumPy, pandas, SciPy, Astropy, Matplotlib, Requests and PyArrow. The two ground processes run concurrently to recycle the raw files. The frozen selection and sector tables in this directory are the inputs.

```bash
cd daylight/palomar
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python reduce.py &
reducer=$!
python acquire.py
wait "$reducer"
python search.py
python search.py --adjacent
python recovery.py
python recovery.py --adjacent
python peers.py
python tails.py
python -B aliases.py
python -B movies.py
python -B movies.py --adjacent
python -B space.py
python -B edge.py
python -B position.py
python figure.py
python verify.py
```

The [coverage proxy](reduce.py) uses [NASA sector summaries](https://heasarc.gsfc.nasa.gov/docs/tess/sector56_summary.html). A one-day overlap of nominal date boundaries goes to the later sector. The TESS extraction and source-centered clock reuse [the earlier independent code](../../isolated/palomar/movie.py). The archived numerical hashes omit ZIP metadata. Catalog snapshots can change with later releases.

## Data credits

The field check used [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940) from ESA as distributed via [VizieR](https://vizier.idia.ac.za/viz-bin/VizieR?-source=I/355/gaiadr3). TESS full-frame images were obtained from the Mikulski Archive for Space Telescopes at STScI using [TESScut](https://mast.stsci.edu/tesscut/docs/api.html). Funding for the [TESS mission](https://doi.org/10.1117/1.JATIS.1.1.014003) is provided by NASA's Science Mission Directorate. The [spacecraft trajectory](../../footprints/vectors.csv) comes from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) provides ZTF [DR24](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf), with survey processing described by [Masci et al.](https://doi.org/10.1088/1538-3873/aae8ac).

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.
