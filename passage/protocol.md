# Do stars brighten at both ends of a predicted interplanetary trip?

A new question suggested by the [Kepler beam search](../relay/protocol.md) is whether we could predict two events **days apart** from the periods of two planets. Suppose there are brief luminous episodes at departure and arrival, perhaps scattered light or thermal emission from the same recurrent transfer. The two dates are linked by celestial mechanics. Knowing just one planet's clock would be insufficient to schedule both.

[Guillochon & Loeb](https://arxiv.org/abs/1508.03043) modelled the detectability of beamed propulsion. Here we look for a different observable, paired optical brightening along the line of sight to the unresolved system. Oppositely directed narrow beams would not generally illuminate us twice. Ordinary spacecraft would be far too faint. This test assumes unusually luminous activity visible from the same direction at both ends.

## Predicting the clock

Use the [899 confirmed planets at 357 stars](../relay/planets.csv) and the existing Kepler data split. For every ordered pair with departure period P and destination period Q use an ideal coplanar, prograde, circular [Hohmann transfer](https://science.nasa.gov/learn/basics-of-space-flight/chapter4-1/). Its ellipse reaches the other orbital radius half an orbit later. In units of days the elapsed time is

    τ = 0.5 × [(P^(2/3) + Q^(2/3)) / 2]^(3/2).

The stellar mass cancels. Set phase zero at transit and solve for departure time t from

    phase_destination(t + τ) − phase_departure(t) = 0.5 cycles (mod 1).

The opportunities repeat every S = 1 / |1/P − 1/Q|. The opposite trip generally has a different starting phase. Treat BKJD as the observed clock throughout, neglecting the few minutes of differential light travel across these systems. Ignore eccentricity, inclination differences, timing variations, finite burns and planetary gravity. The catalog clock must predict **both** events without adjustment. Measure the effect of timing errors with injections.

## A control that preserves the travel time

1. Use the same [quality and transit masks](../relay/model.py) as the beam survey. Keep only trips entirely within one observing quarter. For each endpoint take the three adjacent long cadences centered on the sample nearest its prediction. Require three good measurements at each end. Remove the local median as in the beam survey and sum its clipped residuals over the three samples. Standardize the resulting sums by their median and scaled median absolute deviation within the quarter. Clip again at ±5. Use PDCSAP for discovery and confirmation.
2. A pair earns the smaller positive part of its two endpoint scores. A single flare earns nothing if the other endpoint is below the local baseline. Keep per-endpoint results too. Repeat the calculation at 4,095 other launch phases, shifting **both** endpoints by the same fraction of S in every orbit and quarter. The travel time, recurrence period and telescope data stay fixed. For each quarter subtract the mean pair score across all usable trips at all phases. Sum these centered scores across quarters and divide by the square root of the total usable trip count. This is a relative score, with no Gaussian interpretation.
3. Require at least eight observed trips in at least three quarters. Compare the predicted phase with all 4,096 phases meeting those cuts and with 70–130% of the observed trip count. Count ties against the prediction and include phase zero. Require 256 comparable phases. Nearby phase trials are correlated. This tests whether the physical phase stands out among shifts of the same travel schedule. Transit masking, stellar rotation and near-resonant clocks can violate exchangeability.
4. Use Q0–8 for selection, retaining the eight smallest upper rank fractions with at most one direction per star. Resolve ties by larger score, then KIC and planet identifiers. Publish the entire list of directions, the eight selected schedules and their Q9–17 dates before retrieving any later light curves. Early curves are being downloaded and used for another statistic. We have seen survey progress and individual early examples. The new ranking uses only the rule above.
5. In Q9–17 require the same coverage, an upper rank fraction times eight at most 0.05, positive centered results for both endpoints individually, and at least three distinct quarters with a pair whose two standardized responses both exceed +1. Inspect individual events, SAP, background, centroid motion and detector pixels for survivors. The two searches share observations and cannot serve as independent confirmations of each other.

Evaluate sensitivity by inserting paired pulses into real early flux before detrending. Include the effects of unequal coverage, displaced endpoints and the need for the events to recur. An unusual phase under this very restricted timing model would motivate astronomical checks. It would not identify a transport system.
