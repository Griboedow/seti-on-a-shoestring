# Can small changes steer an already bright, irregular source?

**No sky measurement showed the predicted pair of return branches.** Across 20 stars we found only five frequency tiles with enough peaks on all required target visits. Every one was in the same interference-prone band. In simulations, the receiver could read many choices from strong, well-separated branches. Making an injected source three times brighter did not rescue a smaller relative intervention.

## Why look at the next pulse area?

An oscillator already producing energetic pulses could in principle be steered by small changes to its state. The separation of the two allowed outcomes has to exceed the receiver's combined measurement and prediction errors. [Symbolic control experiments](https://doi.org/10.1103/PhysRevLett.70.3031) motivate this possibility. They provide no evidence for the controllability of a star.

Here the [receiver](receiver.py) finds individual bright maxima and estimates pulse area over three samples. It learns how the next pulse area varies with the present one. It gets no recurrence formula, clock or message. We fit two displaced curves with the same unknown shape. They must predict both later visits better than either a single curved relation or a split linear trend. Both branches have to be populated over similar starting levels. The [protocol](protocol.md) gives thresholds and alternatives. The [earlier timing test](../intervals/README.md) used the intervals between pulses.

## What was measurable?

We studied [28 groups of Green Bank pointings](selection.md) to 20 stars. The first target and comparison reused earlier data. For the later two visits and comparisons we fetched [112 additional sets of four time blocks](manifest.csv). This added 160.35 seconds in each direction class at 349.53 µs per sample. They share dates and equipment with the first study. The [lock](lock.json) fixed the discovery results and analysis before scoring the later data. It has no external timestamp.

- Of 896 sequence–tile combinations, 754 had three valid windows in every scan, covering all 20 stars. Raw channel cuts still leave interference.
- Only nine [discovery fits](forecast.csv) had at least 48 transitions for training. Five had sufficient data for the remaining discovery windows and both later targets. All five were near **1,542.66 MHz**, a [known shared feature](../joint_radio/README.md) of this data set.
- The [five sequences](validation.csv) were HIP 56802, HIP 9094, HIP 22762, HIP 68469 and HIP 113421. No training fit met all shape criteria. We evaluated every available model anyway. Every later predictive gain for these five was negative against the better alternative.

This chiefly constrains the opportunity to see such a pattern in these short recordings. Missing or extra peaks destroy the ordering. The absence of sufficiently long trains at other frequencies does not exclude intermittent emission.

## A smooth source can also make two branches

![Two simulated return plots on the same recorded background, showing a driven map and a smoothly oscillating sequence](branches.png)

The [figure](figure.py) shows the first placement where both simulations passed the main test. The next pulse in a smooth oscillation may be brighter or fainter at the same present height, depending on whether the sequence is rising or falling. A software preflight prompted a [secondary check](branch_plan.md) before the sky analysis. Inferred branch choices must have weak autocorrelation at lags of one through sixteen pulses in both later visits. The two examples give peak absolute correlations of 0.095 and 0.883 on the first later visit.

## How large an intervention was visible?

The [simulator](inject.py) adds rectangular pulses to archived channel values before rounding, clipping, channel masking and detection. A pulse lasts one sample with a fractional start. For a state u between zero and one, its area per channel is A × (0.25 + 0.75u). Units are digital code values integrated for one sample. The state follows a skew tent with an unknown peak. A bit displaces the next state by ±d from the centred update. Both branches have expanding slopes. No conversion to emitted energy or actuator work is available.

Each of the [original conditions](recovery.csv) has 112 placements. The counts below include all losses. In the driven rows 100 met the channel-coverage requirement. Added signals can change mask eligibility.

| Signal | A | d | Enough transitions and coverage | Two branches | Also irregular |
|---|---:|---:|---:|---:|---:|
| Driven | 4 | 12% | 69 | 0 | 0 |
| Driven | 12 | 12% | 90 | 0 | 0 |
| Driven | 32 | 4% | 97 | 0 | 0 |
| Driven | 32 | 8% | 97 | 6 | 6 |
| Driven | 32 | 12% | 97 | 41 | 41 |
| Single map, shuffled areas or two independent modes, each | 32 | — | 97 | 0 | 0 |
| Smooth oscillation | 32 | — | 98 | 78 | 0 |
| Repeating seven-bit drive | 32 | 12% | 97 | 47 | 0 |
| Driven in both directions | 32 | 12% | 105 | 1 | 1 |
| Driven with clipped peaks | 32 | 12% | 97 | 1 | 1 |

In the 41 successful trials the inferred upper or lower branch agreed with 34,511 of 34,705 known choices on correctly matched consecutive peaks in later scans. This conditions twice on success. It excludes missed events and unsuccessful placements. A repeating deliberate command would also fail the irregularity check. One shared-direction trial passed both checks. Independent localization would be essential.

## A failed brightness prediction

We [predicted](brightness_plan.md) that tripling the pulse area scale would improve detection at ±4%. On [fresh paired draws](brightness.csv) both 32 and 96 gave **zero of 112**. At 96 all 100 covered trials had enough peaks. At A = 32 and ±12%, 25 of those same placements passed both checks. The latter two settings have identical absolute input displacement, 2.88 digital code samples per channel. Their dynamics and normalized branch separation differ. This comparison shows the limit of this fitted receiver. It gives no universal lower bound.

A random internal switch obeying the same conditional update as a fair command stream would produce the same observations. Two return branches alone establish neither the cause of the switch nor the presence of a message.

## Replay

Run `python verify.py` offline in this directory to audit the [trial table](trials.csv), time separation, gate decisions, model calculations and known synthetic example. For a full replay use the [project environment](../../requirements.txt), archive access and the following commands.

```sh
python acquire.py
python search.py forecast
python search.py validate
python inject.py
python brightness.py
python figure.py
python verify.py
```

The input script uses the [existing archive reader](../joint_radio/inputs.py) with a separate ignored cache. The [trained curves](models.json) and [follow-up lock](brightness_lock.json) preserve the fitted values and separate the calibration stages. Exact numerical replay can depend on library versions.
