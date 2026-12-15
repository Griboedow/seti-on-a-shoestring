# Do warm stars return to two fixed infrared levels?

**None of the three stars returned often enough to both predicted levels.** Each had eleven usable visits from 2019 onward. At most two visits fell in the less frequent state. One star, C37, shows evidence that the two bands sometimes vary together. That is also expected for changing dust emission.

![Three pairs of early and late NEOWISE light curves with the fitted levels fixed](visits.png)

## From infrared outliers to a prediction

We used [Contardo & Hogg's 53 outliers](https://arxiv.org/abs/2403.18941) and [16 warm dust systems](https://arxiv.org/abs/2607.06684) from the observing log of Su et al. One star belongs to both samples. C50 and D05 are the same source, Gaia DR3 2942418533272205312, with the same 12 comparison stars. We keep both field labels for reproducibility. Counts across the two samples must not be added as independent detections. Earlier work used some of the same photometry. Our contribution is the [two-state prediction and test](protocol.md).

Of the 53 primary stars, seven passed the early amplitude cuts and four also passed the colour and recurrence cuts. The latter group included C50. Five of eleven usable known dust systems passed these cuts, demonstrating a natural route into the selection. Four more dust systems were too bright under the predeclared limits, and J1044 yielded no calibrated early visits. None of the 801 usable field comparison entries passed the amplitude cut. They represent **789 distinct comparison sources**, owing to the overlap above.

We ranked eligible primary stars by the log likelihood advantage of two fixed levels over a continuous distribution with matching mean and covariance. The [three highest-ranked predictions](https://github.com/Griboedow/seti-on-a-shoestring/blob/c6c80db/switching/predictions.csv) were published before the later measurements were requested. The third already had a negative early advantage. We kept it under the original ranking rule and did not update any level, colour, occupancy or zero point.

| Source | Early W2 step | Early high / low | Later high / low | Later log advantage | Largest continuous-model rank | Adjusted |
|---|---:|---:|---:|---:|---:|---:|
| C41 · J232403.43+450335.3 | 7.18% | 7 / 4 | 10 / 1 | −1.39 | 0.523 | 1.000 |
| C05 · J061138.61−331821.6 | 5.52% | 6 / 4 | 1 / 10 | −4.10 | 0.812 | 1.000 |
| C37 · J182712.33−375133.7 | 5.77% | 3 / 7 | 2 / 9 | +1.07 | 0.125 | 0.375 |

Each later state needed at least three visits, including both observing directions. None passed. C50 had all eleven later visits nearer its upper level. The other four eligible dust comparisons all favoured continuous variation. [Early levels](early_levels.csv) · [Later tests](late_levels.csv) · [Calibrated visits before](early_visits.csv) and [after](late_visits.csv) the split.

## Did the colour of the change repeat?

The [separate colour check](colour_plan.md) used W2 alone to assign groups before measuring W1. C41's early variable component looked too blue for its previously published 450 K estimate. Only one later visit was in the low W2 group. This cannot test whether that colour discrepancy persists. C05 had only two high visits.

C37 had three high and eight low W2 visits. Their weighted W1 difference was +0.127 ± 0.043 mJy, or 2.90%. The measured change lies close to both the earlier +0.160 mJy difference and the +0.119 mJy estimate for a 940 K component changing area. At the same visits the 12 comparison stars ranged from −1.23% to +1.41%. The centroid shifted by about 0.061 arcsec between groups. Leaving out one visit at a time gives +0.068 to +0.161 mJy. The error bars describe the fixed groups, with possible shared two-band systematics.

Under tighter position and image-fit cuts C37 retained only two high W2 visits and its joint likelihood advantage reversed sign. Keeping only the highest frame quality left five visits in all. A correlated change is plausible, but the evidence does not establish two fixed operating states. [Field comparison](diagnostics.csv) · [Measurement checks](robustness.csv)

## How much could we miss?

We added a randomly occupied two-level component to the measured comparison visits. Its W1 step was 0.88 times its W2 step in flux density. Each trial kept the measured timing, background residuals and error bars and used independent fair state assignments. The denominator is 781 field entries with enough visits in both halves, representing 769 distinct comparison sources. The same timings and states were reused across amplitudes. Even with perfect classification, only 537 of the 781 assignments meet the recurrence and direction requirements in both halves.

| Added W2 step relative to the original median | Early eligible | Passed all tests except top-three competition | Fraction recovered |
|---|---:|---:|---:|
| 0% | 0 | 0 | 0% |
| 5% | 94 | 35 | 4.5% |
| 10% | 417 | 241 | 30.9% |
| 20% | 610 | 442 | 56.6% |
| 40% | 632 | 531 | 68.0% |

These [injections](recovery.csv) were made in calibrated visits. They skip image-level selection losses and competition for the first three places. The test **often misses genuine steps near the measured 5–7% scale**. Our result rules out a claim of strong, regular recurrence for the three particular predictions. It places only a weak constraint on a broader population.

## Reproduction and credits

The [NEOWISE Reactivation Single-exposure Source Table](https://irsa.ipac.caltech.edu/Missions/wise.html) was queried through NASA/IPAC IRSA. Counts in the [early](early_manifest.csv) and [late](late_manifest.csv) manifests include replicated fields and position matches. Of 168,888 and 184,719 matched rows, 136,399 and 137,246 survived the measurement flags. Field calibration yielded 8,656 and 9,264 visits. We use published AllWISE and Gaia positions, measured motions for the primary sample and local comparison stars selected from AllWISE. NEOWISE is a project of the Jet Propulsion Laboratory and Caltech, funded by NASA.

From this directory, the supplied visit tables suffice for `python levels.py`, `python levels.py --late`, `python diagnostics.py`, `python recovery.py` and `python figure.py`. The thermal calculation uses `python thermal.py`. To repeat the archive queries, run `python stars.py --catalog`, `python visits.py`, `python levels.py`, then `python visits.py --late`. Run `python robustness.py` with that exposure cache. Rebuilding the initial catalog can change source ordering if an upstream table changes. The [published lock](prediction.json) identifies the original inputs.
