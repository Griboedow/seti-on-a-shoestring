# Looking for light at both ends of a journey

**No pair of brightenings repeated on a predicted schedule.** Seven of eight Kepler systems had enough coverage to test. The strongest paired result was Kepler-100 c → b. An apparent departure signal in a different system, Kepler-524, changed sign when we tested departures whose arrivals the telescope could not measure.

![Seven measured ranks fall outside the decision region. At Kepler-524 the departure brightness depends strongly on whether the other endpoint could be used.](departures.png)

## A clock with no fitted phase

[Two orbital periods and two times of transit](protocol.md) predict the possible departures and arrivals for ideal circular Hohmann transfers. We asked whether both ends were unusually bright at those times, assuming light visible to the same distant observer from both ends. Ordinary spacecraft would be far too faint. The predicted phase competed against 4,095 shifts that retain the travel time and interval between opportunities.

Of 1,578 directions at 357 stars, [1,237 at 317 stars](early.csv) had enough early coverage. We [published eight schedules and their dates](https://github.com/Griboedow/seti-on-a-shoestring/commit/b14b7d5) before retrieving Q9–17. We measured [293 complete later opportunities](late_pairs.csv) in corrected flux. The table counts a strong quarter only if a trip had a score above +1 at both ends. Each score is a robustly scaled sum over three exposures.

| Direction | Travel time in days | Complete trips | Strong quarters | Later upper rank |
|---|---:|---:|---:|---:|
| Kepler-100 c → b | 4.850 | 14 | 0 | 0.0439 |
| Kepler-524 c → b | 2.292 | 85 | 4 | 0.1325 |
| Kepler-342 c → e | 5.778 | 102 | 1 | 0.1548 |
| Kepler-150 e → c | 8.888 | 28 | 2 | 0.2701 |
| Kepler-398 b → d | 2.700 | 26 | 0 | 0.8783 |
| Kepler-172 b → c | 2.277 | 19 | 0 | 0.9568 |
| Kepler-32 c → b | 3.640 | 14 | 0 | 0.9962 |
| Kepler-223 d → b | 5.437 | 5 | 0 | Insufficient coverage |

The [decision](checked.csv) required an upper rank no larger than 0.00625, positive scores at both endpoints and at least three strong quarters. Missing coverage counted as a failure. Kepler-100 had an adjusted rank of 0.351, with individual ranks of 0.053 and 0.040. None of its 14 trips had two endpoints above +1. The aperture-flux rank of 0.0267 also missed the cutoff. [No departure and arrival shared an exposure](endpoint_checks.csv) in the measured schedules.

## Kepler-524 and a prediction for the omitted trips

Every 2.475376 days the simple model predicts a departure from c. The journey would take 2.292318 days. Among 85 complete later trips the **departure alone** had rank 0.00692 in corrected flux and 0.00049 in aperture flux. Arrival ranks were 0.358 and 0.327. These two reductions use the same photons.

In quarter 14, 13 of 14 measured departures lay above the local baseline. [Omitting this quarter](quarters.csv) changed the corrected departure rank to 0.197. We made a [further prediction](https://github.com/Griboedow/seti-on-a-shoestring/blob/343eb5e/passage/missing_plan.md) before extracting a different group of departure measurements. If this clock were recurring through Q14, it should still predict excess light when a transit mask or data gap prevented measurement of the other endpoint.

There were [eight such departures](missing_trips.csv) in Q14. Their mean score was **−0.935**, compared with **+1.116** for the 14 complete trips. The predicted brightening ranked **0.9813** across [2,349 comparable phases](missing_Q14.csv). Aperture flux gave −0.959 and a straight-line baseline gave −0.697. In the other late quarters the 55 omitted departures averaged +0.155, and in Q0–8 the 61 averaged −0.220. [All channels and injections](missing.csv) are available.

This is a failed within-data prediction. We had already used these light curves in detrending and phase comparisons. Missing arrivals select particular orbital phases. The sign reversal cannot identify its cause. Inserting a three-exposure flash at every usable Q14 departure with twice the single-exposure scatter passed this check. One times the scatter missed, at rank 0.065. These are examples at one phase.

## Limits and reproduction

[Artificial paired flashes](sensitivity.md) at four times the scatter passed 79 of 128 trials. A departure alone also passed 23 times. Ordinary fluctuations sometimes complete the pair. [Timing errors](../passage_orbits/README.md) can move one endpoint outside the intended window. The [alignment test](../relay/findings.md) uses the same measurements and cannot independently confirm a trip.

Run the [Kepler data retrieval](../relay/README.md) first. From this directory use `python clocks.py`, `python checks.py`, `python survey_pairs.py` and `python survey_pairs.py --late`. Then run `python recovery.py`, `python endpoints.py`, `python quarters.py`, `python missing.py` and `python figure.py`. The published [lock](lock.json) records the inputs and [predictions](predictions.csv). The transit masks, quarter boundaries and dates are fixed throughout.
