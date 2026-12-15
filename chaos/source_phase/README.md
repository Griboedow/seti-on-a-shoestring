# Can a burst carry a phase change on its narrow peaks?

**The measured angles did not follow the predicted rule.** Artificially rotating each whole peak through angles of up to 12° made the rule readable in all 64 trials. Rotating only a fraction estimated from the peak's intensity above its surroundings gave **zero of 64**. A bright source can still offer little control over the received polarization.

![Observed position-angle offsets in interleaved bands on two bursts and the sensitivity of the simulated receiver to the controlled fraction](peaks.png)

## What is actually measured?

**Frequency-order correction.** The original selection note describes the raw filterbank order. A [receiver-noise comparison](../two_sites/README.md) shows that the calibrated B2 array runs in the opposite direction. This analysis uses channel indices, interleaved sets and each channel's own reference throughout. No value or group depends on which end has the highest frequency. The original locked note is retained for provenance.

[Hewitt et al.](https://arxiv.org/abs/2308.12118) observed nearly complete linear polarization and position-angle swings in FRB 20220912A. We measured the angle difference between a three-bin peak and its surroundings within 512 µs using their calibrated Nançay data. Each difference uses the phase of Q+iU relative to its local reference, divided by two. A fixed per-channel angle cancels. A common shift of electric-field phase is invisible in Stokes data. A change of **relative phase of the two circular modes** can rotate the measured direction without changing intensity.

The [intensity selection](intensity.md) accepted 85 and 54 narrow maxima in B1 and B2. These include fine structure in broader components. They differ from the 27 and 18 microshots identified manually by the authors. B3 contributed 13 comparison peaks, too few for the specified test.

| Burst | Median absolute angle in sets A / B | Same sign | Expected given local sign counts | Median set difference |
|---|---:|---:|---:|---:|
| B1 | 0.32° / 0.22° | 51/85 | 41.1 | 0.35° |
| B2 | 0.34° / 0.25° | 17/54 | 26.1 | 0.51° |
| B3 | 0.15° / 0.10° | 4/13 | 6.2 | 0.16° |

The [two frequency sets](sky.csv) never reached the required 70% sign agreement. All measured absolute offsets were below 2.03°. At the fixed 12° scale, the [quadratic map](../phase_magnitude/README.md) predicted **only positive signs one step ahead and only negative signs two steps ahead**. Each accuracy simply reproduced the relevant sign frequency. This test assumes one symbol on every selected peak and a reset every sixteen peaks.

The low agreement in B2 was opposite to the prediction. The upper probability under the conditional comparison was 0.9982 and the exploratory inclusive lower probability was 0.0101. Changing the [frequency split](partitions.csv) raised the count to 22 for raw channel parity and 21 for contiguous halves. Only 5/999 random balanced partitions gave 17 or fewer agreements. These are repeated analyses of the same tiny offsets. Reference windows can overlap, frequency weighting varies, and this reverse direction was noticed after scoring. It provides no independent evidence of an inverted code.

## How much of the peak has to rotate?

In the [primary injection](summary.csv), a common rotation affected all three bins, including noise and other emission. We tested the same rule across the two sets, both forecast directions, two horizons and both bursts. At a known 3° scale the map passed in 57/64 placements. At 6°, 12° and 24° it passed 64/64. A stochastic mimic with the right one-step relation passed that shorter check in 64/64 at 12° and **never passed both**. All other comparison families failed the joint check. A time-dependent instrumental rotation can still imitate the model.

The [follow-up](dilution.md) applied the 12° model to only part of the linear polarization. A receiver informed of the rotating fraction passed 64/64 times at one half, 56/64 at one quarter and 0/64 at one tenth. The unadjusted reader failed even at one half. Each placement uses the same measured backgrounds.

Interpolating I from the flanks gave a [median excess fraction](fractions.csv) of 7.0% and 5.8% in B1 and B2. Only 24/139 peaks reached one quarter. With those individual fractions and perfect knowledge of them, the receiver read 7,361/8,896 simulated signs (82.7%) but **never established the sequence rule**. This assumes two initially aligned contributions with the same fractional polarization. The estimate does not separate real physical sources. The next observational requirement is high contrast of the component that can change, along with a sufficiently bright reference.

## Reproduction and data

Run `python verify.py` offline to recompute the [intensity selection](peaks.csv) from [profiles](profiles.npz), [angles](angles.csv) from [channel sums](sums.npz), independent sign probabilities, [forecasts](directions.csv), [trials](trials.csv) and [blend tests](dilution.csv). For the raw audit run `python retrieve.py` then `python verify.py --raw`. The latter reprocesses all three Stokes arrays. `python intensity.py`, `python forecast.py`, `python dilution.py` and `python figure.py` reproduce the products. The local [intensity lock](intensity_lock.json), [phase lock](phase_lock.json) and [later blend lock](blend_lock.json) preserve the analysis choices. They have no external timestamp.

The [source survey](survey.md) and [phase protocol](protocol.md) give the physics and controls. Derived from D. M. Hewitt et al., [Dense forests of microshots in bursts from FRB 20220912A, reproduction package](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We used the authors' channel masks, subtracted off-burst means, normalized and grouped channels, extracted peak and reference sums, and simulated rotations. The [archive hashes](archive.json) identify the original files.
