# A viewing-angle prediction succeeds on all 30 usable pairs

**The fainter star looked more variable in every eligible pair when the two stars crossed Gaia's detector nearly side by side.** The reported measurement uncertainty increased in every pair as well. This was the prediction from [HD 139139 B](../gaiapair/findings.md), where Gaia recorded three deep dimmings and two brightenings. The suspect geometry in that system is typical of other pairs in this sample.

![Scatter and formal error increase together at small projected separations](geometry.png)

## Independent test

We [published the prediction and sample](https://github.com/Griboedow/seti-on-a-shoestring/blob/08f7147/scanpairs/protocol.md) before obtaining the 40 comparison stars' epoch data. Each pair has a sky separation of 2.4–4.5 arcseconds and similar component magnitudes to HD 139139. The stars remain well separated on the sky even when they cross at nearly the same position along the scan.

We projected the catalogued east and north displacement on the [Gaia DR4 scan direction](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). For each fainter star we compared absolute separations along that axis of at most 0.5 arcsecond with those of at least 1 arcsecond. Each measurement was normalized by the star's median G flux. We took medians inside time groups and then across groups. At least two near groups and four far groups were required. Each eligible star supplied one sign per test.

| Quantity | Near larger | Median near / far | HD 139139 B | Rotation rank |
|---|---:|---:|---:|---:|
| Absolute deviation from median light | 30 / 30 | 5.93 | 4.91 | 1 / 2,000 |
| Reported uncertainty | 30 / 30 | 4.32 | 3.69 | 1 / 2,000 |

Both endpoints pass the fixed rule. With independent fair signs the one-sided probability of 30 out of 30 is 2⁻³⁰ for each. The same instrument observed all stars, and the endpoints are correlated. We do not multiply these probabilities or interpret them as a probability of instrumental origin. The [rotation comparison](rotations.csv) instead assigned a random orientation to each pair while preserving its measured brightness, errors, time groups and scan directions. Eligibility changed with rotation, so we compared (wins − losses) divided by the square root of the number eligible. None of 1,999 randomized sets reached the observed value for either endpoint.

[Individual results](comparisons.csv) · [Test summary](tests.csv) · [HD 139139 B with identical cuts](hd139139.csv)

## What entered the comparison?

All 3,177 photometry records had a matching astrometric transit identifier. Of those, 2,997 had usable G flux and uncertainty and at least eight CCD samples. Another 127 lacked a finite scan angle. Of 2,870 remaining visits, 261 were near, 2,431 far and 178 intermediate. Ten systems lacked enough independent time groups for the sign comparison. They remain in the descriptive counts below.

| Excursion from median light | Near, 261 visits | Far, 2,431 visits |
|---|---:|---:|
| Faint by more than 3.5 uncertainty scales | 53 | 14 |
| Bright by more than 3.5 uncertainty scales | 60 | 65 |
| Faint by more than 1.5% | 110 | 150 |
| Bright by more than 1.5% | 78 | 238 |

The scale is the larger of the robust scatter and reported uncertainty. These visits are correlated. The counts show how often both signs of apparent variability appear. The 3.5-scale and fixed-percentage cuts overlap.

The [exploratory checks](sensitivity.csv) repeat the same calculation with altered sampling. Restricting the flux reference and groups to visits with measured angles, or keeping only the first photometric visit in each group, preserved all 30 signs for each outcome. Removing the 3.5-scale excursions left 23 eligible systems. Both near quantities were still larger in all 23, with median ratios 3.64 and 4.34.

## Interpretation and reproduction

[Scan-angle effects in Gaia](https://www.aanda.org/articles/aa/pdf/2023/06/aa45353-22.pdf) have been studied before. This comparison checks the specific geometry picked after inspecting HD 139139 B. It gives a strong reason to discount its three isolated dimmings. It does not identify a particular detector defect, establish that every outlier is artificial, or explain the [independent K2 event list](../smear/findings.md). The two observatories did not see the same dips.

The [fixed sample](systems.csv) is sufficient to repeat the test. To regenerate it, run `python select_sample.py` and `python identities.py` from this directory, using the [nearby-star catalogue](../twins/findings.md). Four component identifiers changed between releases. The selected stars have distinct identifiers.

Follow the [bulk retrieval instructions](bulk/README.md), then run `python compare.py --bulk`, `python sensitivity.py` and `python plot.py`. The [visit table](visits.csv) also supports the sensitivity checks offline. The initial multi-source DataLink attempt failed on an assumption about FITS packaging. We used the bulk archive for every result and verified both products of the first two stars against individual DataLink downloads. The optional [single-source downloader](download.py) now requests one star at a time.
