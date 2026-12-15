# A timing motif that does not continue

Two signals from widely separated directions have strikingly similar sequences of three millisecond gaps. In the archived fits, [FRB 20210523C](https://chime-frb.ca/catalogs/catalog2/FRB20210523C) gives 7.107, 6.885 and 7.791 ms. [FRB 20221210C](https://chime-frb.ca/catalogs/catalog2/FRB20221210C), a burst of FRB 20220912A, gives 6.995, 6.902 and 7.904 ms starting at its second component. **The following gap is 12.594 versus 7.769 ms.** The shared pattern fails to extend to the next fitted component.

![Measured intensity alongside the fitted model and dedispersed dynamic spectra](comparison.png)

Green dashed lines mark the four components in each selected window. Purple marks the other components. White frequency strips are masked data. Components are fitted jointly and overlap. Similarity to fractions of a millisecond in the fitted values should not be interpreted as physical clock precision. The native sampling time is about 0.983 ms. Individual arrival times at the reference frequency have reported uncertainties of about 0.66–2.18 ms in these windows. Covariances matter for time differences.

## Method

The [CHIME/FRB Collaboration's second catalog](https://arxiv.org/abs/2601.09399) has 5,045 rows for 4,539 events. A uniform redshift stretches all arrival intervals by a factor and decreases frequencies by the reciprocal factor. At each step we compare both the product of the time gap and the geometric mean of the adjacent peak frequencies, and the ratio of those two peak frequencies. The score is the largest absolute log difference across the resulting vector. If the same physical time-frequency sequence were replayed at a different redshift, both quantities would be preserved, ignoring propagation and measurement effects. A ratio is scale-free. The product also tests the absolute clock.

The code sorts on dispersion-corrected arrival times, removes excluded events and sidelobe detections, and uses consecutive windows of three and four components. It requires time gaps ≥ 1 ms, fitted peaks at 405–795 MHz, different cataloged sources and sky separations above 5 degrees. A source may contribute several windows, with dependencies retained in resampling.

| Components | Eligible windows | Events | Source labels | Pairs searched | Best worst-factor deviation | Scale permutation p | Local scale jitter p |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 138 | 91 | 46 | 8,719 | 2.37% | 0.3032 | 0.3954 |
| 4 | 47 | 25 | 15 | 966 | 6.07% | 0.0446 | 0.1698 |

Each null repeats the complete pair search 9,999 times. One randomly assigns observed log time scales to entire events, preserving within-event gap ratios. The other changes each event's scale by a factor drawn log-uniformly between 0.8 and 1.25. Both leave the observed spectra and order intact. These are sensitivity tests, not complete astrophysical noise models. Even the smaller of the two four-component p-values becomes 0.0892 after accounting for the two window lengths alone.

## Follow-up

We downloaded the two [CADC intensity files](https://doi.org/10.11570/25.0066), verified the fitted times and compared the profiles to the data. The next interval, using the same product as in the search, disagrees by a factor of 1.68. The four frequency-scaled width ratios span roughly 0.28 to 1.50. Peak-frequency ratios between bursts change across the window, from 1.10 to 0.99. The second profile is strongly blended. The files are the underlying observations, so this is a check on the fit, not a second detection. The continuation test is retrospective because overlapping windows entered the scan. [Downward frequency drifts](https://doi.org/10.3847/1538-4357/ad59aa) also occur in ordinary complex radio bursts.

The leading three-component pair is FRB 20190519A and FRB 20230605C. Its similarity is routine under both controls. No candidate here requires an artificial emitter.

## Reproduction

Run `python patterns.py` and `python waterfalls.py`. The inputs are from the [CHIME/FRB Collaboration](https://chime-frb.ca/catalogs/catalog2), release 20251231, DOI [10.11570/25.0066](https://doi.org/10.11570/25.0066). The catalog SHA-256 is `5108ada779d279a2547d9f9e73ae25bfdd40d8496d6ba7255ec29c6629057a48`. See [candidate statistics](results.json), [intensity file URLs, hashes and times](followup.json) and [frequency-averaged profiles](profiles.csv).

