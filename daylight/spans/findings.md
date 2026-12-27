# Did any of the eleven dips last two days?

**None of the eleven real Gaia dates shows a robust 48-hour loss.** Eight stars have brighter measurements on both sides within a total span of 10–16 hours under both choices of reference light. Two remain unresolved. The last, **TIC 233618579**, appears dim for at least 104 hours under one analysis and bright over the same interval under the other. We cannot assign that broad change to the star.

![Two-hour TESS measurements for the eleven known variables. TIC 233618579 has a long dark strip only with a reference from the same observing segment. The lower traces distinguish a narrow local peak from a much larger baseline shift.](span.png)

The green bins require a loss of at least half the predicted Gaia-based depth in both reductions. The pale bins meet a stricter return-to-light criterion. Vertical lines mark the Gaia visit and 24 hours on either side. The two panels use the same TESS measurements.

## What counts as a two-day loss?

The [earlier paired study](../../isolated/baseline/findings.md) found eleven simultaneous losses on known variables. Its profiles extended only 20 hours in each direction. We [fixed a new test](plan.md) at the same eleven times. All 16 original stars contribute [shifted controls](controls.csv). There was no search for more favorable dates.

We remeasured the full [TESS movies](../../isolated/baseline/files.csv), retaining 18,692 of 19,047 frames. We summed a two-pixel radius with two background corrections, a median sky and a fitted sky including gradients of the reference image. We call the expected loss in the aperture **D**, obtained from each Gaia G loss, the [TESS color conversion](https://arxiv.org/abs/1905.10694) and the [original image model](../../isolated/sky/frames.md). Positive values denote less light.

We measured normal light outside ±72 hours. Each two-hour bin needs at least three clean half-hour frames. Starting at the Gaia bin, we required successive low bins without gaps. The interval between the inner edges of the first and last had to reach 48 hours. This conservative test needs 26 bins. A separate check looked for two consecutive bins on each side with a measured loss plus twice the robust scatter below 0.5 D in both reductions. If the **outer edges** of those pairs are less than 48 hours apart, the measurements argue against an uninterrupted two-day loss at that depth. These margins describe the data. They are not contact times or confidence intervals.

| Choice of normal light | Brighter on both sides within 48 h | Sustained | Unresolved |
|---|---:|---:|---:|
| [Full sector](plan.md) | 10 | 0 | 1 |
| [Same segment](segment.md), exploratory | 8 | 1 | 2 |

The full-sector reference gave at most three consecutive low bins around the Gaia time. Three of the eleven did not clear the new two-reduction depth threshold even in the central bin. This does not undo the local single-exposure measurements. The [event table](events.csv) includes these failures. After five shifted controls on two sector 20 stars appeared to stay low, we repeated the test without crossing a recorded gap longer than 12 hours. TIC 199548811 lacked a clear later return in both tests. TIC 219095759 lost its short bracket after that change.

## Why the apparent 104-hour loss is inconclusive

TIC 233618579 is Gaia 2253088376890879488, already classified ECL. The [catalog cone](../../isolated/baseline/names.csv) gives **AISV-BD J283.925+63.149**, [VSX 10848420](https://www.aavso.org/vsx/index.php?view=detail.top&oid=10848420), 0.16″ away. VSX lists an EA binary with a 9.368-day period and an r-band range of 14.92–15.17 mag. This is a measurement check on a known variable.

* In [54 consecutive low bins](profiles.csv) centered from −54 to +52 hours, the same-segment reference gives the long result. The central median-sky and fitted-sky deficits are +6.32 D and +2.19 D. The full-sector reference instead gives −5.14 D and −1.37 D. The central median-sky estimate exceeds even the predicted total target light of 5.98 D.
* In the separate [field check](field.md), using the median within ±36 hours, the target loses **5.11 D versus 0.99 D** depending on sky estimation. One nearby aperture gives **+6.59 D versus −2.36 D**. Only one of eight comparison apertures exceeded D, and the wide target median stayed below the light budget. Neither formal veto fired. The [mismatches](comparison.csv) still make the wide signal unreliable.
* A narrower local dip survives. Against the 10–20 hour flanks, the central four hours lost 0.84 D and 0.98 D. With the [published period held fixed](phase.md), one cycle earlier the estimates were −0.32 D and +0.38 D. One cycle later they were +0.25 D and +0.66 D. No other whole or half cycle in the [same movie](phase.csv) reached 0.5 D in both estimates. These few dates do not settle the orbital period.

## Sensitivity limits

We inserted a single rectangular loss of D into both extracted series, integrating over each exposure. These tests complement the [pixel simulations](../recovery/findings.md). Each column counts sustained runs out of the same 92 shifted times.

| Reference | Unmodified | 6 h | 48 h | 60 h |
|---|---:|---:|---:|---:|
| Full sector | 5 | 5 | 6 | 56 |
| Same segment | 0 | 1 | 2 | 56 |

The five unmodified sector passes are repeated measurements on the two stars with unstable sector 20 references. They also pass all three insertions. Five segment controls lacked enough reference data. **Sensitivity right at 48 hours is poor** because the run rule requires low bins extending beyond the nominal two days. Even a 60-hour injection sometimes receives a short bracket, four times with the sector reference and once with the segment reference. The data cannot exclude every shallow or interrupted loss.

## Reproduce

From the repository root with the [existing dependencies](../../isolated/requirements.txt) run

```sh
export OPENBLAS_NUM_THREADS=1
python daylight/spans/verify.py
python daylight/spans/runs.py
python daylight/spans/phase.py
python daylight/spans/plot.py
```

The [verifier](verify.py) reconstructs all decisions from [compact light curves](curves.csv.gz) and [field measurements](field.csv.gz). We also checked the pixels using independent normal equations with `verify.py --zips`. To regenerate the curves, use the [original 16 cached archives](../../isolated/baseline/findings.md#reproduce) and `python daylight/spans/extract.py`.

[Project](../../README.md)
