# Did NEOWISE or the selected HEASARC observatories overlap the events?

**No simultaneous measurement turned up in these archives.** The nearest NEOWISE exposure ended 26.245 days before the first HD 139139 dip. At LHS 1817 the closest pointing missed an accepted infrared scan by 4.957 days. With zero temporal coverage, these data give no limit on simultaneous brightness changes.

## HD 139139

The [28 K2 intervals](../../smear/events.csv) span 83.54 hours of dips between 29 August and 19 November 2017. The [NEOWISE source query](neowise.csv) returned 305 records on 302 distinct frames within 12″, including flagged measurements. Frame 118 of scan 84689a was the last before the first dip. The next frame came 88.642 days after the final dip.

We checked for exposures missing from the source table. The [IRSA image index](images.csv) returned zero rows within 0.0034° over MJD 57990–58080. The [same query at MJD 57963–57968](https://irsa.ipac.caltech.edu/SIA?POS=circle+234.276+-19.143+0.0034&RESPONSEFORMAT=CSV&TIME=57963+57968) returned [26 W1/W2 frame sets](control.csv), including **two** absent from the source list. This checks that the index could return images in this field.

For the [interval comparison](intervals.csv), K2 BKJD + 54832.5 gives BJD(TDB) − 2400000.5. We converted NEOWISE MJD(UTC) to TDB, added Earth's projected barycentric light travel time and allowed half a [7.7 s exposure](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec1_3.html) on each side. The [timestamp uncertainties](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec2_2.html) and omitted low Earth orbit position are small compared with the gaps. Even extending the windows by 15 minutes each way yielded zero matches.

## Pointing logs at both stars

The [HEASARC searches](queries.csv) returned no candidate HD 139139 pointings during the padded interval. At LHS 1817 we compared all 316 [accepted WISE and NEOWISE scan means](../../floor/target.csv) with 102 [archive records](pointings.csv) over MJD 55268–60372. We used the logged start and stop times and allowed 15 minutes on both sides for timing differences. All returned rows had stop times. The Swift logs overlap and their records need not represent separate observations.

| Archive | Radius | LHS records | Closest gap before padding |
|---|---:|---:|---:|
| [INTEGRAL science windows](https://heasarc.gsfc.nasa.gov/W3Browse/integral/intscw.html) | 4° | 85 | 4.957 d |
| Swift pointings | 0.5° | 6 | 6.489 d |
| Swift UVOT | 0.5° | 11 | 6.494 d |
| XMM-Newton, Chandra, NuSTAR, NICER | 0.5° | 0 | — |

The closest INTEGRAL record has zero good optical monitoring time. Among 42 windows with positive OMC time the nearest gap is **10.514 days**. This is also the shortest gap across all logs for the 27 WISE scans in 2010. The [comparison](comparison.csv) includes every pointing in the cones regardless of detector footprint. Other products and wider fields remain outside this check. X-rays alone cannot establish whether the optical or infrared flux changed.

## Reproduce

The [plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/61e3b79/outside/coverage/plan.md) predates the comparison. With Python 3.10+, NumPy, pandas, requests and Astropy, run `python timing.py --check` and `python verify.py` here offline. [Timing](timing.py) regenerates the tables without `--check`. [Verification](verify.py) independently evaluates the barycentric correction and 32,232 pointing–scan pairs. For live retrieval run [`python retrieve.py`](retrieve.py) with an empty scratch cache and `python verify.py --refresh-control`.

[Independent telescopes](../README.md) · [All results](../../RESULTS.md)
